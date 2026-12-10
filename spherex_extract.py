#!/usr/bin/env python3
"""
spherex_extract.py

Build one SPHEREx spectrum CSV per Gaia star (source_id.csv), in the format wow_gas_pipeline.py
reads for its ice stage (wavelength_um, flux, flux_err, ...).

Method: forced PSF photometry on SPHEREx Level 2 spectral images (IRSA, DR1 + QR3)
  1. SIA search at IRSA for every Level 2 image that overlaps the selected stars.
  2. Read only what is needed from each ~65 MB image with HTTP byte ranges:
       - the FITS headers (WCS, time, detector, flags definitions)
       - an 11x11-pixel stamp around each star from IMAGE, FLAGS and VARIANCE
         (the IRSA server accepts up to 100 byte ranges per request, so one request
         carries ~9 stamps); kilobytes per star instead of megabytes
       - the ePSF table, once per detector and calibration version (not per image).
  3. Move each star to the image epoch with its Gaia proper motion.
  4. Fit the SPHEREx ePSF of the nearest PSF zone at the star position, together with
     neighbouring Gaia stars that are not much fainter, plus a constant background,
     weighted by the VARIANCE plane and with bad pixels masked (FLAGS).
  5. Flux in uJy = fitted amplitude (MJy/sr summed over the PSF) x pixel solid angle.
     Wavelength and bandwidth at the star position come from the image's spectral WCS.
  6. Each star then has one point per image (~300-500 points across 0.75-5.0 um, several
     epochs). Robust outliers are marked use=0.

Why not the easier routes:
  * The DR1 all-sky spectral cube is for visualisation only (IRSA), not for photometry.
  * The IRSA cutout service always copies the ~3.9 MB ePSF table into every cutout.
  * The IRSA Spectrophotometry Tool handles one source per run.

Usage:
  python spherex_extract.py                       # stars inside the two Big Ear beams
  python spherex_extract.py --select radius --radius-arcmin 10
  python spherex_extract.py --select all          # every star in ice_targets.csv (hours)
  python spherex_extract.py --max-stars 5         # quick test

The run is resumable: finished images are recorded in the checkpoint folder.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import io
import json
import logging
import re
import threading
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
import astropy.units as u
from astropy.coordinates import SkyCoord
from scipy.ndimage import map_coordinates

import warnings
from astropy.wcs import FITSFixedWarning
warnings.filterwarnings("ignore", category=FITSFixedWarning)

log = logging.getLogger("spx")

HERE = Path(__file__).resolve().parent
TARGETS = HERE / "wow_output" / "tables" / "ice_targets.csv"
OUTDIR = HERE / "spherex_spectra"
CKPT = HERE / "wow_output" / "cache" / "spherex_extract"

FIELDS = {"RA19h25m26s": SkyCoord("19h25m26s", "-26d57m00s"),
          "RA19h28m18s": SkyCoord("19h28m18s", "-26d57m00s")}
BEAM_ARCMIN = (8.0, 40.0)            # Big Ear beam, full widths (RA, Dec), as in the pipeline
COLLECTIONS = ("spherex_dr1", "spherex_qr3")
NPIX = 2040
HALF = 5                             # stamp = 11 x 11 native pixels
MAX_RANGES = 100                     # IRSA nginx limit of byte ranges per request
GAIA_EPOCH_MJD = 57388.5             # Gaia DR3 reference epoch J2016.0
NEIGHBOUR_DMAG = 4.0                 # fit neighbours up to this much fainter than the target

# FLAGS bits that make a pixel unusable (names from the FLAGS header / IRSA intro tutorial).
# Kept as good: SOURCE (21, "pixel mapped to a known source": our star!), FULLSAMPLE (12),
# PHANMISS (14).
BAD_BITS = {0: "TRANSIENT", 1: "OVERFLOW", 2: "SUR_ERROR", 6: "NONFUNC", 7: "DICHROIC",
            9: "MISSING_DATA", 10: "HOT", 11: "COLD", 15: "NONLINEAR", 17: "PERSIST",
            19: "OUTLIER", 20: "CROSSTALK", 22: "GHOST", 23: "GHOST_FPA", 24: "GHOST_EXT",
            25: "STREAK", 26: "BLOOM", 27: "SNOWBALL", 28: "HALO"}
BAD_MASK = int(sum(1 << b for b in BAD_BITS))

# Columns of the measurement checkpoint (one row per star per image), in a fixed order.
MEAS_COLS = ["source_id", "obs_id", "detector", "release", "mjd", "x_pix", "y_pix", "n_good_pix",
             "core_bad_pix", "core_flags", "wavelength_um", "bandwidth_um", "flux", "flux_err",
             "flux_err_noise", "background_MJy_sr", "chi2_red", "n_neighbours_fit", "blended",
             "epsf_zone", "status"]


# --------------------------------------------------------------------------------------
# HTTP with byte ranges
# --------------------------------------------------------------------------------------
_tls = threading.local()


def session() -> requests.Session:
    if not hasattr(_tls, "s"):
        _tls.s = requests.Session()
    return _tls.s


def _get(url, rng: str, timeout=120):
    last = None
    for attempt in range(6):
        try:
            r = session().get(url, headers={"Range": f"bytes={rng}"}, timeout=timeout, stream=True)
            if r.status_code == 206:
                return r.headers.get("Content-Type", ""), r.content
            r.close()                                  # 200 = range ignored: do NOT download
            raise IOError(f"HTTP {r.status_code} for byte ranges")
        except Exception as exc:                       # noqa: BLE001
            last = exc
            time.sleep(min(60, 2 ** attempt))
    raise last


def fetch(url, start, length) -> bytes:
    _, data = _get(url, f"{start}-{start + length - 1}")
    return data


def fetch_many(url, ranges: list[tuple[int, int]]) -> dict[int, bytes]:
    """Fetch many (start, length) ranges, MAX_RANGES per request. Returns {start: bytes}."""
    out = {}
    for i in range(0, len(ranges), MAX_RANGES):
        part = ranges[i:i + MAX_RANGES]
        ctype, body = _get(url, ",".join(f"{s}-{s + n - 1}" for s, n in part))
        segs = []                                      # (start, bytes) as returned
        if "multipart/byteranges" in ctype:
            boundary = re.search(r"boundary=(\S+)", ctype).group(1).strip('"').encode()
            pos = 0
            while True:
                b = body.find(b"--" + boundary, pos)
                if b < 0:
                    break
                hdr_end = body.find(b"\r\n\r\n", b)
                if hdr_end < 0:
                    break
                m = re.search(rb"Content-Range: bytes (\d+)-(\d+)/", body[b:hdr_end], re.I)
                if not m:
                    break
                s0, s1 = int(m.group(1)), int(m.group(2))
                d0 = hdr_end + 4
                segs.append((s0, body[d0:d0 + s1 - s0 + 1]))
                pos = d0 + s1 - s0 + 1
        else:                                          # a single range comes back plain
            segs.append((part[0][0], body))
        for s, n in part:                              # map requested ranges onto segments
            for s0, blob in segs:
                if s0 <= s and s + n <= s0 + len(blob):
                    out[s] = blob[s - s0:s - s0 + n]
                    break
            else:
                raise IOError(f"range {s}+{n} missing from response")
    return out


# --------------------------------------------------------------------------------------
# FITS layout from headers only
# --------------------------------------------------------------------------------------
def read_header(url, off):
    buf = b""
    while True:
        chunk = fetch(url, off + len(buf), 2880 * 12)
        if not chunk:
            raise IOError("END card not found")
        start = len(buf)
        buf += chunk
        for i in range(start - start % 80, len(buf) - 79, 80):
            if buf[i:i + 80].rstrip() == b"END":
                hlen = (i + 80 + 2879) // 2880 * 2880
                return fits.Header.fromstring(buf[:i + 80].decode("ascii")), hlen


def layout(url, n_hdus=7) -> dict:
    """{EXTNAME: (header, data_offset, data_bytes)} read with small range requests."""
    out, off = {}, 0
    for k in range(n_hdus):
        h, hlen = read_header(url, off)
        nax = h.get("NAXIS", 0)
        nbytes = abs(h["BITPIX"]) // 8 * int(np.prod([h[f"NAXIS{i}"] for i in range(1, nax + 1)])) \
            if nax else 0
        nbytes = (nbytes + h.get("PCOUNT", 0)) * h.get("GCOUNT", 1)
        out[h.get("EXTNAME", "PRIMARY" if k == 0 else f"HDU{k}")] = (h, off + hlen, nbytes)
        off += hlen + (nbytes + 2879) // 2880 * 2880
    return out


def read_table_hdu(url, lay, name):
    h, d0, n = lay[name]
    raw = fetch(url, d0, n)
    blob = (fits.PrimaryHDU().header.tostring().encode("ascii") + h.tostring().encode("ascii")
            + raw + b"\0" * ((-n) % 2880))
    with fits.open(io.BytesIO(blob)) as hl:
        return fits.BinTableHDU(data=hl[1].data.copy(), header=hl[1].header.copy())


_cal_lock = threading.Lock()
_cal_cache: dict = {}


def calib_key(h, kind):
    src = [str(v) for v in h.get("HISTORY", []) if "Calibration source file" in str(v)]
    return (kind, str(h.get("DETECTOR")), src[0] if src else "")


def get_calib(url, lay, name):
    """ePSF or WCS-WAVE table: identical for all images sharing detector + calibration file."""
    key = calib_key(lay[name][0], name)
    with _cal_lock:
        ev = _cal_cache.get(key)
        if ev is None:
            ev = _cal_cache[key] = {"evt": threading.Event(), "val": None}
            owner = True
        else:
            owner = False
    if owner:
        try:
            ev["val"] = read_table_hdu(url, lay, name)
            log.info(f"  calibration cached: {key}")
        finally:
            if ev["val"] is None:                      # let a later image retry the download
                with _cal_lock:
                    _cal_cache.pop(key, None)
            ev["evt"].set()
    ev["evt"].wait()
    if ev["val"] is None:
        raise IOError(f"calibration {key} unavailable")
    return ev["val"]


# --------------------------------------------------------------------------------------
# ePSF model
# --------------------------------------------------------------------------------------
class EPSF:
    def __init__(self, hdu):
        t = hdu.data
        self.xc, self.yc = np.asarray(t["XCENTER"], float), np.asarray(t["YCENTER"], float)
        self.psf = np.asarray(t["EPSF"], float)       # (nzone, 33, 33), x-fast
        self.ovs = int(hdu.header.get("OVSMPX", 5))
        self.c = (self.psf.shape[-1] - 1) / 2.0

    def zone(self, x, y):
        return int(np.argmin((self.xc - x) ** 2 + (self.yc - y) ** 2))

    def render(self, z, xs, ys, X, Y):
        """ePSF of zone z centred at (xs, ys), sampled at native pixel centres X, Y.

        Normalised to unit total flux using a full grid around the star, so a neighbour
        whose PSF is cut by the stamp edge keeps the right amplitude."""
        p = self.psf[z]
        oy = self.c + self.ovs * (Y - ys)
        ox = self.c + self.ovs * (X - xs)
        m = map_coordinates(p, [oy.ravel(), ox.ravel()], order=3, mode="constant", cval=0.0)
        gx, gy = np.meshgrid(np.arange(-8, 9) + np.round(xs), np.arange(-8, 9) + np.round(ys))
        full = map_coordinates(p, [(self.c + self.ovs * (gy - ys)).ravel(),
                                   (self.c + self.ovs * (gx - xs)).ravel()],
                               order=3, mode="constant", cval=0.0).sum()
        return (m / full).reshape(X.shape) if full > 0 else m.reshape(X.shape)


# --------------------------------------------------------------------------------------
# Star selection, neighbours, image list
# --------------------------------------------------------------------------------------
def select_stars(args) -> pd.DataFrame:
    t = pd.read_csv(TARGETS, dtype={"source_id": "int64"})
    c = SkyCoord(t["ra"].values * u.deg, t["dec"].values * u.deg)
    keep = np.zeros(len(t), bool)
    for f in FIELDS.values():
        dra = (c.ra - f.ra).wrap_at(180 * u.deg).deg * np.cos(f.dec.rad) * 60
        ddec = (c.dec - f.dec).deg * 60
        if args.select == "beams":
            keep |= (dra / (BEAM_ARCMIN[0] / 2)) ** 2 + (ddec / (BEAM_ARCMIN[1] / 2)) ** 2 <= 1
        elif args.select == "radius":
            keep |= np.hypot(dra, ddec) <= args.radius_arcmin
        else:
            keep |= True
    s = t[keep].sort_values("phot_g_mean_mag").reset_index(drop=True)
    if args.max_stars:
        s = s.head(args.max_stars)
    for col in ("pmra", "pmdec"):
        if col not in s.columns:
            s[col] = 0.0
    s[["pmra", "pmdec"]] = s[["pmra", "pmdec"]].fillna(0.0)
    return s


def gaia_neighbours(stars, gmax: float) -> pd.DataFrame:
    """All Gaia DR3 stars (G < gmax) around the selected stars, for blending corrections."""
    from astroquery.gaia import Gaia
    Gaia.ROW_LIMIT = -1
    c = SkyCoord(stars["ra"].values * u.deg, stars["dec"].values * u.deg)
    cen = SkyCoord(ra=float(np.mean(stars["ra"])) * u.deg, dec=float(np.mean(stars["dec"])) * u.deg)
    rad = float(cen.separation(c).deg.max()) + 0.03
    cache = CKPT / f"gaia_neighbours_{cen.ra.deg:.3f}_{cen.dec.deg:.3f}_{rad:.3f}_{gmax:.1f}.csv"
    if cache.exists():
        return pd.read_csv(cache, dtype={"source_id": "int64"})
    where = (f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {cen.ra.deg:.6f}, "
             f"{cen.dec.deg:.6f}, {rad:.4f})) AND phot_g_mean_mag < {gmax}")
    log.info(f"Gaia neighbours: G < {gmax} within {rad:.2f} deg")
    try:                                               # IRSA's copy of Gaia DR3 (same host as SPHEREx)
        from astroquery.ipac.irsa import Irsa
        df = Irsa.query_tap("SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag "
                            f"FROM gaia_dr3_source {where}").to_table().to_pandas()
    except Exception as exc:                           # noqa: BLE001
        log.warning(f"IRSA Gaia query failed ({exc}); trying the ESA Gaia archive")
        df = Gaia.launch_job_async("SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag "
                                   f"FROM gaiadr3.gaia_source {where}").get_results().to_pandas()
    df.columns = [c.lower() for c in df.columns]
    df[["pmra", "pmdec"]] = df[["pmra", "pmdec"]].fillna(0.0)
    df.to_csv(cache, index=False)
    return df


def find_images(stars) -> list[str]:
    """SIA overlap search around groups of stars (one circle per ~0.3 deg cell)."""
    from astroquery.ipac.irsa import Irsa
    cache = CKPT / "images.json"
    key = sorted(int(x) for x in stars["source_id"])
    if cache.exists():
        d = json.loads(cache.read_text())
        if d.get("stars") == key:
            return d["urls"]
    cell = 0.3
    gx = np.floor(stars["ra"] * np.cos(np.radians(stars["dec"])) / cell)
    gy = np.floor(stars["dec"] / cell)
    urls = set()
    for (_, _), grp in stars.groupby([gx, gy]):
        c = SkyCoord(grp["ra"].values * u.deg, grp["dec"].values * u.deg)
        cen = SkyCoord(ra=np.median(grp["ra"]) * u.deg, dec=np.median(grp["dec"]) * u.deg)
        rad = float(cen.separation(c).deg.max()) + 0.01
        for col in COLLECTIONS:
            for attempt in range(4):
                try:
                    t = Irsa.query_sia(pos=(cen, rad * u.deg), collection=col)
                    break
                except Exception as exc:               # noqa: BLE001
                    log.warning(f"SIA {col} failed ({exc}); retrying")
                    time.sleep(10 * (attempt + 1))
            else:
                raise RuntimeError("SIA search failed")
            urls.update(str(x) for x in t["access_url"])
    urls = sorted(urls)
    cache.write_text(json.dumps({"stars": key, "urls": urls}))
    log.info(f"SIA: {len(urls)} Level 2 images overlap the selected stars")
    return urls


# --------------------------------------------------------------------------------------
# One image
# --------------------------------------------------------------------------------------
def propagate(df, mjd):
    dt = (mjd - GAIA_EPOCH_MJD) / 365.25
    dec = df["dec"].values + df["pmdec"].values * dt / 3.6e6
    ra = df["ra"].values + df["pmra"].values * dt / 3.6e6 / np.cos(np.radians(df["dec"].values))
    return ra, dec


def read_rows(url, lay, ext, rows: dict) -> dict:
    """{row: float array of NPIX} holding the requested column intervals (NaN elsewhere).

    Plain images: one byte range per (row, interval). Tile-compressed images (in practice
    FLAGS: RICE_1, one tile per row): read each row's heap descriptor, then the compressed
    row, and decompress it with astropy's RICE codec."""
    hh, d0, _ = lay[ext]
    out = {}
    if hh.get("ZIMAGE"):
        if hh["ZCMPTYPE"].strip() != "RICE_1" or hh["ZTILE1"] != NPIX or hh["ZTILE2"] != 1 \
                or hh["ZNAXIS1"] != NPIX:
            raise ValueError(f"{ext}: unsupported compression layout")
        from astropy.io.fits.hdu.compressed._codecs import Rice1
        zv = {hh[f"ZNAME{i}"].strip(): hh[f"ZVAL{i}"] for i in range(1, 10) if f"ZNAME{i}" in hh}
        codec = Rice1(blocksize=int(zv.get("BLOCKSIZE", 32)), bytepix=int(zv.get("BYTEPIX", 4)),
                      tilesize=NPIX)
        rlist = sorted(rows)
        r0, r1 = rlist[0], rlist[-1]
        desc = np.frombuffer(fetch(url, d0 + r0 * hh["NAXIS1"], (r1 - r0 + 1) * hh["NAXIS1"]),
                             dtype=">i4").reshape(-1, 2)          # (nbytes, heap offset) per row
        heap = d0 + hh.get("THEAP", hh["NAXIS1"] * hh["NAXIS2"])
        req = [(heap + int(desc[r - r0, 1]), int(desc[r - r0, 0])) for r in rlist]
        got = fetch_many(url, req)
        for r, (s, _) in zip(rlist, req):
            vals = np.asarray(codec.decode(np.frombuffer(got[s], dtype=np.uint8)), dtype=np.int64).ravel()[:NPIX]
            zdt = {32: ">i4", 16: ">i2", 8: "u1"}.get(abs(hh["ZBITPIX"]))
            if vals.size != NPIX:                                 # raw bytes returned
                vals = np.frombuffer(got[s], dtype=zdt).astype(np.int64)
            out[r] = vals.astype(float)
        return out
    if hh["NAXIS1"] != NPIX or hh["NAXIS2"] != NPIX:
        raise ValueError(f"{ext} is not {NPIX}x{NPIX}")
    dt = {-32: ">f4", -64: ">f8", 32: ">i4", 16: ">i2"}[hh["BITPIX"]]
    bpp = abs(hh["BITPIX"]) // 8
    req = [(d0 + (r * NPIX + a) * bpp, (b - a + 1) * bpp) for r, ivs in rows.items() for a, b in ivs]
    got = fetch_many(url, req)
    k = 0
    for r, ivs in rows.items():
        line = np.full(NPIX, np.nan)
        for a, b in ivs:
            line[a:b + 1] = np.frombuffer(got[req[k][0]], dtype=dt)
            k += 1
        out[r] = line
    return out


def process_image(url, stars, nbr) -> list[dict]:
    lay = layout(url)
    h = lay["IMAGE"][0]
    if str(h.get("L2DQAFLG", "Pass")).strip() != "Pass":
        return []
    mjd = float(h["MJD-AVG"])
    w = WCS(h)
    ra, dec = propagate(stars, mjd)
    x, y = w.all_world2pix(ra, dec, 0)
    ins = (x > HALF + 0.5) & (x < NPIX - HALF - 1.5) & (y > HALF + 0.5) & (y < NPIX - HALF - 1.5)
    if not ins.any():
        return []
    st = stars[ins].copy()
    st["x"], st["y"] = x[ins], y[ins]

    # neighbours that can fall inside any stamp
    nra, ndec = propagate(nbr, mjd)
    nx, ny = w.all_world2pix(nra, ndec, 0)
    nb = nbr.assign(x=nx, y=ny)
    nb = nb[(nb.x > -10) & (nb.x < NPIX + 10) & (nb.y > -10) & (nb.y < NPIX + 10)]

    # pixel windows (row -> merged column intervals), then byte ranges per extension
    win = {}
    for xs, ys in zip(st.x, st.y):
        x0, y0 = int(round(xs)) - HALF, int(round(ys)) - HALF
        for r in range(y0, y0 + 2 * HALF + 1):
            win.setdefault(r, []).append((x0, x0 + 2 * HALF))
    rows = {}
    for r, iv in win.items():
        iv.sort()
        merged = [list(iv[0])]
        for a, b in iv[1:]:
            if a <= merged[-1][1] + 1:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        rows[r] = merged
    planes = {ext: read_rows(url, lay, ext, rows) for ext in ("IMAGE", "FLAGS", "VARIANCE")}

    epsf = EPSF(get_calib(url, lay, "EPSF"))
    wtab = get_calib(url, lay, "WCS-WAVE")
    hdul = fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU(data=wtab.data, header=wtab.header,
                                                              name="WCS-WAVE")])
    sw = WCS(h, fobj=hdul, key="W")
    sw.sip = None
    omega_sr = float(h["OMEGA_MEDIAN"]) * (np.pi / 180 / 3600) ** 2
    to_ujy = omega_sr * 1e12                          # MJy/sr * sr -> MJy -> uJy
    det = int(h["DETECTOR"])
    release = url.split("/spherex/")[1].split("/")[0]

    out = []
    for s in st.to_dict("records"):
        xs, ys = s["x"], s["y"]
        x0, y0 = int(round(xs)) - HALF, int(round(ys)) - HALF
        Y, X = np.mgrid[y0:y0 + 2 * HALF + 1, x0:x0 + 2 * HALF + 1]
        img = np.array([planes["IMAGE"][r][x0:x0 + 2 * HALF + 1] for r in range(y0, y0 + 2 * HALF + 1)])
        flg = np.array([planes["FLAGS"][r][x0:x0 + 2 * HALF + 1] for r in range(y0, y0 + 2 * HALF + 1)])
        var = np.array([planes["VARIANCE"][r][x0:x0 + 2 * HALF + 1] for r in range(y0, y0 + 2 * HALF + 1)])
        good = np.isfinite(img) & np.isfinite(var) & (var > 0) & (flg >= 0) & \
            ((flg.astype(np.int64) & BAD_MASK) == 0)
        cx, cy = int(round(xs)) - x0, int(round(ys)) - y0
        core_bad = int((~good[cy - 1:cy + 2, cx - 1:cx + 2]).sum())
        bits_core = int(np.bitwise_or.reduce(np.nan_to_num(flg[cy - 1:cy + 2, cx - 1:cx + 2], nan=0).astype(np.int64).ravel()))
        rec = dict(source_id=int(s["source_id"]), obs_id=str(h.get("OBSID")), detector=det,
                   release=release, mjd=mjd, x_pix=xs, y_pix=ys, n_good_pix=int(good.sum()),
                   core_bad_pix=core_bad, core_flags=bits_core)
        wl, bw = sw.pixel_to_world(xs, ys)
        rec["wavelength_um"] = float(u.Quantity(wl).to(u.um).value)
        rec["bandwidth_um"] = float(u.Quantity(bw).to(u.um).value)
        if core_bad > 0 or good.sum() < 60:
            rec.update(flux=np.nan, flux_err=np.nan, status="bad_core_pixels")
            out.append(rec)
            continue
        z = epsf.zone(xs, ys)
        cols = [epsf.render(z, xs, ys, X, Y)]
        nn = nb[(np.abs(nb.x - xs) < HALF + 4) & (np.abs(nb.y - ys) < HALF + 4) &
                (nb.source_id != s["source_id"]) &
                (nb.phot_g_mean_mag < s["phot_g_mean_mag"] + NEIGHBOUR_DMAG)]
        n_nb, blended = 0, False
        for q in nn.to_dict("records"):
            if np.hypot(q["x"] - xs, q["y"] - ys) < 0.7:   # unresolvable: same PSF
                blended = True
                continue
            cols.append(epsf.render(epsf.zone(q["x"], q["y"]), q["x"], q["y"], X, Y))
            n_nb += 1
        cols.append(np.ones_like(img))
        A = np.stack([c[good] for c in cols], axis=1)
        wgt = 1.0 / var[good]
        Aw = A * np.sqrt(wgt)[:, None]
        bw_ = img[good] * np.sqrt(wgt)
        coef, *_ = np.linalg.lstsq(Aw, bw_, rcond=None)
        cov = np.linalg.pinv(Aw.T @ Aw)
        resid = bw_ - Aw @ coef
        dof = max(int(good.sum()) - A.shape[1], 1)
        chi2r = float(resid @ resid / dof)
        amp, amp_err = coef[0], float(np.sqrt(cov[0, 0]))
        rec.update(flux=float(amp * to_ujy),
                   flux_err=float(amp_err * np.sqrt(max(1.0, chi2r)) * to_ujy),
                   flux_err_noise=float(amp_err * to_ujy),
                   background_MJy_sr=float(coef[-1]), chi2_red=chi2r,
                   n_neighbours_fit=n_nb, blended=blended, epsf_zone=z, status="ok")
        out.append(rec)
    return out


# --------------------------------------------------------------------------------------
# Per-star CSVs
# --------------------------------------------------------------------------------------
def mark_outliers(d: pd.DataFrame, nsig=5.0) -> np.ndarray:
    """use=0 for points far from a running median in wavelength (cosmic rays, residual bad pixels)."""
    use = np.isfinite(d["flux"].values) & (d["status"].values == "ok")
    if use.sum() < 10:
        return use
    # A failed PSF fit (chi2 far above the star's typical value) also inflates its own error
    # bar, which would hide it from the residual test below: reject it directly.
    chi = d["chi2_red"].values
    use &= ~(chi > 10 * np.nanmedian(chi[use]))
    o = np.argsort(d["wavelength_um"].values)
    f = d["flux"].values[o]
    e = d["flux_err"].values[o]
    ok = use[o]
    med = np.full(f.size, np.nan)
    idx = np.where(ok)[0]
    for k, i in enumerate(idx):
        nbh = idx[max(0, k - 5):k + 6]
        med[i] = np.median(f[nbh])
    r = f - med
    mad = 1.4826 * np.nanmedian(np.abs(r[ok] - np.nanmedian(r[ok])))
    bad = ok & (np.abs(r) > nsig * np.hypot(e, mad))
    out = use.copy()
    out[o[bad]] = False
    return out


def write_star_csvs(meas: pd.DataFrame, stars: pd.DataFrame, outdir: Path) -> pd.DataFrame:
    outdir.mkdir(parents=True, exist_ok=True)
    cols = ["wavelength_um", "flux", "flux_err", "bandwidth_um", "use", "detector", "obs_id", "release",
            "mjd", "x_pix", "y_pix", "chi2_red", "n_good_pix", "n_neighbours_fit", "blended",
            "background_MJy_sr", "flux_err_noise", "status", "core_flags"]
    rows = []
    for sid, d in meas.groupby("source_id"):
        d = d.sort_values("wavelength_um").reset_index(drop=True)
        d["use"] = mark_outliers(d).astype(int)
        good = d[d["use"] == 1]
        d[[c for c in cols if c in d.columns]].to_csv(outdir / f"{int(sid)}.csv", index=False,
                                                      float_format="%.6g")
        snr = (good["flux"] / good["flux_err"]).median() if len(good) else np.nan
        rows.append(dict(source_id=int(sid), n_images=len(d), n_used=len(good),
                         n_bad_core=int((d["status"] == "bad_core_pixels").sum()),
                         wl_min=good["wavelength_um"].min() if len(good) else np.nan,
                         wl_max=good["wavelength_um"].max() if len(good) else np.nan,
                         median_snr=snr,
                         flux_1p25um_uJy=_near(good, 1.25), flux_2p2um_uJy=_near(good, 2.2),
                         flux_3p5um_uJy=_near(good, 3.5)))
    idx = pd.DataFrame(rows).merge(stars[["source_id", "ra", "dec", "phot_g_mean_mag"] +
                                         [c for c in ("teff_gspphot", "azero_gspphot") if c in stars]],
                                   on="source_id", how="left")
    idx.to_csv(outdir / "_index.csv", index=False, float_format="%.6g")
    return idx


def _near(d, wl, frac=0.04):
    s = d[np.abs(d["wavelength_um"] - wl) < frac * wl]["flux"]
    return float(s.median()) if len(s) else np.nan


# --------------------------------------------------------------------------------------
def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--select", choices=("beams", "radius", "all"), default="beams")
    p.add_argument("--radius-arcmin", type=float, default=10.0)
    p.add_argument("--max-stars", type=int, default=0)
    p.add_argument("--workers", type=int, default=16)
    p.add_argument("--outdir", default=str(OUTDIR))
    p.add_argument("--neighbour-gmax", type=float, default=19.0)
    a = p.parse_args(argv)

    CKPT.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s | %(levelname)-7s | %(message)s",
                        datefmt="%H:%M:%S",
                        handlers=[logging.StreamHandler(), logging.FileHandler(CKPT / "extract.log")])
    # The spectral WCS (key W) triggers a harmless SIP notice for every image; SIP is then
    # switched off for it, as in the IRSA tutorial.
    from astropy import log as astropy_log
    astropy_log.setLevel("ERROR")
    stars = select_stars(a)
    log.info(f"{len(stars)} stars selected ({a.select}); G = {stars.phot_g_mean_mag.min():.1f}"
             f"..{stars.phot_g_mean_mag.max():.1f}")
    nbr = gaia_neighbours(stars, a.neighbour_gmax)
    urls = find_images(stars)

    meas_file = CKPT / "measurements.csv"
    done_file = CKPT / "done_images.txt"
    done = set(done_file.read_text().split()) if done_file.exists() else set()
    todo = [x for x in urls if x not in done]
    log.info(f"{len(urls)} images, {len(done)} already done, {len(todo)} to process "
             f"with {a.workers} workers")
    lock = threading.Lock()
    t0, n_ok, n_fail = time.time(), 0, 0
    with cf.ThreadPoolExecutor(a.workers) as ex:
        futs = {ex.submit(process_image, x, stars, nbr): x for x in todo}
        for k, fut in enumerate(cf.as_completed(futs), 1):
            x = futs[fut]
            try:
                recs = fut.result()
                with lock:
                    if recs:                           # fixed columns: rows always line up
                        pd.DataFrame(recs).reindex(columns=MEAS_COLS).to_csv(
                            meas_file, mode="a", index=False, header=not meas_file.exists())
                    with open(done_file, "a") as fh:
                        fh.write(x + "\n")
                n_ok += 1
            except Exception as exc:                   # noqa: BLE001
                n_fail += 1
                log.warning(f"image failed (will retry on next run): {x.split('/')[-1]}: {exc}")
            if k % 25 == 0 or k == len(todo):
                el = time.time() - t0
                log.info(f"  {k}/{len(todo)} images ({n_fail} failed), {el / 60:.1f} min, "
                         f"ETA {el / k * (len(todo) - k) / 60:.1f} min")
    if not meas_file.exists():
        log.error("no measurements")
        return
    meas = pd.read_csv(meas_file, dtype={"source_id": "int64"})
    meas = meas[meas.source_id.isin(stars.source_id)].drop_duplicates(["source_id", "obs_id", "detector"])
    idx = write_star_csvs(meas, stars, Path(a.outdir))
    log.info(f"Wrote {len(idx)} star CSVs to {a.outdir} (index: _index.csv); "
             f"median points used per star = {idx.n_used.median():.0f}, "
             f"median S/N per point = {idx.median_snr.median():.1f}")
    if n_fail:
        log.warning(f"{n_fail} images failed: run again to retry them")


if __name__ == "__main__":
    main()
