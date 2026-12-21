#!/usr/bin/env python3
"""
wow_gas_pipeline.py

Self-correcting pipeline for the Wow! Signal field:

  Stage 1  Gaia  : cone query (DR4 -> falls back to DR3), LSR velocities, quality cuts,
                   candidate stars near the Wow! velocity, statistics, plots.
                   Velocity match (Dec 2026, advice from Prof. Abel Mendez): a star matches when
                   its 1-sigma interval overlaps the Wow! interval, |v - vt| <= sigma_Gaia + 2 km/s,
                   optionally widened by systematic errors (--vsys). Gaia radial velocities are
                   heliocentric and are converted to LSR; a frame check confirms that the published
                   heliocentric Wow! velocity (-84 km/s) maps to the LSR value (-74 km/s).
  Stage 2  HI    : read a local HI4PI / GALFA-HI cube, map gas at the Wow! velocity,
                   extract spectra at the two candidate fields, compare with stars.
  Stage 3  Dust  : ice feasibility check. Uses Gaia GSP-Phot extinction (A0) for every
                   star, plus the SFD dust map at the two fields, and compares them with
                   the extinction thresholds above which ices form.
  Stage 4  Ices  : read per-star SPHEREx spectra (CSV), measure H2O / CO2 / CO ice
                   absorption bands, make maps and statistics.

Ice targets are ALL good-quality Gaia stars in the field, whatever their own velocity.
Ice absorbs light from material in FRONT of a star, so the star's radial velocity says
nothing about the ice, and SPHEREx (R ~ 40-130) cannot resolve a gas velocity anyway.
The velocity selection at -74 km/s is kept only for the Gaia and HI comparisons.
Gaia supplies, per target: position, distance, extinction A0 and effective temperature.
Teff marks cool stars whose own photospheric CO / H2O bands would imitate ice.

Every stage is wrapped in retry / fallback logic:
  * transient errors (HTTP 429/503, timeouts)  -> exponential back-off, retry
  * schema errors (missing table or column)    -> fall back to another table / drop optional columns
  * empty candidate lists                      -> widen the velocity window in steps
  * a failed stage or plot never kills the other stages

Usage:

  python wow_gas_pipeline.py --demo --outdir ./wow_demo          # synthetic data, no network
  python wow_gas_pipeline.py --login           # live Gaia (or set GAIA_USER / GAIA_PASS)
  python wow_gas_pipeline.py --hi-cube cube.fits --spherex-dir ./spherex_spectra

From a notebook:   from wow_gas_pipeline import main;  main(["--demo", "--outdir", "wow_demo"])

SPHEREx spectra format (one CSV per star, named <source_id>.csv):
  wavelength_um, flux, flux_err        (flux_err optional)
The list of stars to extract is written to tables/ice_targets.csv (source_id, ra, dec, ...).
This script does NOT download SPHEREx data: build the CSVs from IRSA SPHEREx products first.
"""
from __future__ import annotations

import argparse
import json
import logging
import os
import sys
import time
import traceback
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

if "ipykernel" not in sys.modules:          # headless unless running inside a notebook
    matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.table import Table
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
from scipy.signal import find_peaks
from scipy.stats import norm, poisson

import warnings
from astropy.wcs import FITSFixedWarning
warnings.filterwarnings("ignore", category=FITSFixedWarning)   # harmless VELO-LSR header fix-up

log = logging.getLogger("wow")
EVENTS: list[str] = []                       # every self-correction is recorded here


# Constants

SOLAR_UVW = (11.1, 12.24, 7.25)              # km/s, Schoenrich et al. 2010 (helio -> LSR)
FIELDS = {                                   # the two candidate positions (J2000)
    "RA19h25m26s": SkyCoord("19h25m26s", "-26d57m00s", frame="icrs"),
    "RA19h28m18s": SkyCoord("19h28m18s", "-26d57m00s", frame="icrs"),
}
BIGEAR_BEAM_ARCMIN = (8.0, 40.0)             # approx. Big Ear beam (RA width, Dec height)
# Revised positions of the two horns from Arecibo Wow! II (Mendez et al. 2025, Table 4), used for a
# beam-level comparison. FIELDS above (close to Ehman's J2000 positions) still set the analysis circles.
FIELDS_REVISED = {
    "East_19h25m02s": SkyCoord("19h25m02s", "-26d57m18s", frame="icrs"),
    "West_19h27m55s": SkyCoord("19h27m55s", "-26d57m13s", frame="icrs"),
}

# Which Gaia data release to use ("dates of data"). Switch with --release or the form.
RELEASES = {
    "dr3":  dict(label="Gaia DR3: released Jun 2022, observations Jul 2014 - May 2017 (stable, recommended now)",
                 tables=("gaiadr3.gaia_source",)),
    "dr4":  dict(label="Gaia DR4: released Dec 2026, observations Jul 2014 - Jan 2020 (new, archive may be busy)",
                 tables=("gaiadr4.gaia_source",)),
    "auto": dict(label="Auto: try DR4 first, fall back to DR3 if it fails",
                 tables=("gaiadr4.gaia_source", "gaiadr3.gaia_source")),
}

# All results (figures, tables, cache, log, report) go to "wow_output" next to this script,
# so the project works wherever it is moved. Use --outdir to choose another folder.
try:
    _HERE = Path(__file__).resolve().parent
except NameError:                                    # code pasted into a notebook cell
    _HERE = Path.cwd()
DEFAULT_OUTDIR = str(_HERE / "wow_output")

# Gaia DR3 keeps ruwe and the GSP-Phot astrophysical parameters directly in gaia_source.
# The *_gspphot columns are optional: if a release lacks them they are dropped, not fatal.
DESIRED_COLS = ["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec",
                "radial_velocity", "radial_velocity_error", "phot_g_mean_mag", "ruwe",
                "azero_gspphot", "ag_gspphot", "teff_gspphot", "distance_gspphot"]
REQUIRED_COLS = ["source_id", "ra", "dec", "parallax", "parallax_error",
                 "radial_velocity", "radial_velocity_error"]
CACHE_VERSION = "v2"                                 # bump when DESIRED_COLS changes

# Illustrative ice windows (microns). Check against the ice literature before publishing.
ICE_BANDS = {
    "H2O": dict(core=(2.90, 3.30), cont=((2.50, 2.80), (3.55, 3.90))),
    "CO2": dict(core=(4.22, 4.32), cont=((3.95, 4.15), (4.40, 4.55))),
    "CO":  dict(core=(4.63, 4.71), cont=((4.50, 4.58), (4.78, 4.95))),
}

# Extinction thresholds (A_V, mag) below which each ice is not expected. These are Taurus
# values (Whittet et al. 2001, 2007); other clouds differ by ~1-2 mag, so treat them as a guide.
ICE_AV_THRESHOLD = {"H2O": 3.2, "CO2": 4.3, "CO": 6.7}
TAU_H2O_PER_AV = 0.072        # tau(3.0 um) ~ 0.072 (A_V - 3.2), Taurus (Whittet et al. 2001)

# Below these Teff the star's OWN photospheric bands fall in the ice windows: the CO
# fundamental (4.6-4.7 um) in cool K/M giants, and water vapour (~2.7-3.2 um) in M stars.
# Ice in those bands is then not measurable with a smooth continuum, so it is flagged.
# The cut-offs are a judgment call; a stellar-template continuum would remove the need.
TEFF_MIN_FOR_BAND = {"H2O": 3800.0, "CO2": 0.0, "CO": 4500.0}


@dataclass
class Config:
    outdir: Path
    demo: bool = False
    radii_deg: tuple = (1.0, 2.0)
    v_target: float = -74.0                  # km/s LSR (Arecibo Wow! Paper II, Table 4)
    v_target_err: float = 2.0                # km/s, 1-sigma error of the Wow! LSR velocity (Paper II)
    v_target_helio: float = -84.0            # km/s heliocentric (Paper II), used only as a frame check
    v_target_helio_err: float = 1.0
    match: str = "overlap"                   # "overlap" (uncertainty intervals) or "window" (fixed +/- v_tol)
    v_sys: tuple = (0.0, 2.0, 5.0)           # km/s, extra systematic widening tried in overlap mode
    v_tol: float = 15.0                      # fixed window (window mode) and HI-map velocity window
    min_candidates: int = 3
    max_retries: int = 4                     # retries inside one operation
    stage_retries: int = 2                   # retries of a whole stage
    base_delay: float = 20.0                 # seconds, exponential back-off base
    hi_cube: str | None = None
    spherex_dir: str | None = None
    refresh: bool = False
    login: bool = False
    release: str = "dr3"
    gaia_tables: tuple = ("gaiadr3.gaia_source",)
    ruwe_max: float = 1.4
    rv_err_max: float = 5.0
    plx_snr_min: float = 5.0
    hi_beam_arcmin: float = 10.0
    dust_map: bool = True                    # query the SFD dust map (IRSA) in the dust stage
    demo_max_spectra: int = 300              # demo only: how many synthetic SPHEREx spectra

    @property
    def cache(self) -> Path:
        return self.outdir / "cache"

    @property
    def figs(self) -> Path:
        return self.outdir / "figures"

    @property
    def tables(self) -> Path:
        return self.outdir / "tables"


# --------------------------------------------------------------------------------------
# Utilities: logging, retry, plotting helpers
# --------------------------------------------------------------------------------------
def setup_logging(cfg: Config) -> None:
    cfg.outdir.mkdir(parents=True, exist_ok=True)
    for d in (cfg.cache, cfg.figs, cfg.tables):
        d.mkdir(exist_ok=True)
    log.handlers.clear()
    log.setLevel(logging.INFO)
    fmt = logging.Formatter("%(asctime)s | %(levelname)-7s | %(message)s", "%H:%M:%S")
    for h in (logging.StreamHandler(sys.stdout), logging.FileHandler(cfg.outdir / "pipeline.log", "w")):
        h.setFormatter(fmt)
        log.addHandler(h)


def note(msg: str) -> None:
    """Log a self-correction event and keep it for the final report."""
    EVENTS.append(msg)
    log.warning(f"SELF-CORRECTION: {msg}")


class SchemaError(Exception):
    """A table or column the query needs does not exist."""


TRANSIENT = ("429", "502", "503", "504", "too many requests", "timed out", "timeout",
             "connection", "temporarily", "reset by peer", "service unavailable", "ssl")
SCHEMA = ("unknown column", "does not exist", "not found", "unknown table", "no such column",
          "invalid table", "cannot find")


AUTH = ("401", "unauthorized", "credentials expiration", "403", "forbidden", "login required")


def brief(exc, n: int = 200) -> str:
    """One-line error text: strip HTML (archives return whole web pages) and truncate."""
    import re
    s = re.sub(r"<style.*?</style>", " ", str(exc), flags=re.S | re.I)
    s = re.sub(r"<[^>]+>", " ", s)
    s = " ".join(s.split())
    return (s[:n] + "...") if len(s) > n else s


def classify(exc: Exception) -> str:
    if isinstance(exc, SchemaError):
        return "schema"
    msg = f"{type(exc).__name__} {exc}".lower()
    if any(h in msg for h in AUTH):
        return "auth"
    if any(h in msg for h in SCHEMA):
        return "schema"
    if any(h in msg for h in TRANSIENT):
        return "transient"
    return "other"


def with_retries(fn, cfg: Config, label: str, on_schema=None, on_auth=None):
    """Call fn() until it works. Back off on transient errors, adapt on schema/auth errors."""
    last = None
    for attempt in range(1, cfg.max_retries + 1):
        try:
            return fn()
        except Exception as exc:                       # noqa: BLE001
            last, kind = exc, classify(exc)
            log.warning(f"[{label}] attempt {attempt}/{cfg.max_retries} failed ({kind}): {brief(exc)}")
            if kind == "auth" and on_auth is not None:
                on_auth(exc)                           # e.g. drop the expired login, retry anonymously
                continue
            if kind == "schema" and on_schema is not None:
                on_schema(exc)                         # may raise if nothing is left to try
                continue
            if kind == "transient":
                delay = min(cfg.base_delay * 2 ** (attempt - 1), 600)
                log.info(f"[{label}] waiting {delay:.1f}s then retrying (archive busy?)")
                time.sleep(delay)
                continue
            if attempt == 1:                           # unknown error: one more quick try
                time.sleep(1.0)
                continue
            break
    raise last


def run_stage(name: str, fn, cfg: Config, results: dict):
    log.info("=" * 78)
    log.info(f"STAGE: {name}")
    log.info("=" * 78)
    err = None
    for attempt in range(1, cfg.stage_retries + 1):
        try:
            out = fn(attempt)
            results["stages"][name] = {"status": "skipped" if out is None else "ok",
                                       "attempts": attempt}
            return out
        except PermissionError as exc:                 # access problem: retrying smaller won't help
            err = exc
            log.error(f"Stage '{name}' stopped: {exc}")
            break
        except Exception as exc:                       # noqa: BLE001
            err = exc
            log.error(f"Stage '{name}' attempt {attempt}/{cfg.stage_retries} failed: {brief(exc)}")
            log.debug(traceback.format_exc())
            if attempt < cfg.stage_retries:
                note(f"stage '{name}' failed ({brief(exc, 120)}); retrying with a degraded/smaller setup")
    results["stages"][name] = {"status": "FAILED", "error": brief(err)}
    log.error(f"Stage '{name}' gave up. Remaining stages will still run.")
    return None


def safe_plot(fn):
    def wrapper(*a, **k):
        try:
            return fn(*a, **k)
        except Exception as exc:                       # noqa: BLE001
            log.warning(f"  plot '{fn.__name__}' failed and was skipped: {exc}")
            plt.close("all")
    wrapper.__name__ = fn.__name__
    return wrapper


def save_fig(fig, path: Path) -> None:
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    log.info(f"  figure saved: {path}")
    if "ipykernel" in sys.modules:
        plt.show()
    plt.close(fig)


def field_midpoint() -> SkyCoord:
    ras = [c.ra.deg for c in FIELDS.values()]
    decs = [c.dec.deg for c in FIELDS.values()]
    return SkyCoord(ra=np.mean(ras) * u.deg, dec=np.mean(decs) * u.deg, frame="icrs")


# --------------------------------------------------------------------------------------
# Gaia backends (real archive and offline demo)
# --------------------------------------------------------------------------------------
class ArchiveBackend:
    """Real Gaia ESA Archive through astroquery."""

    def __init__(self, login: bool):
        from astroquery.gaia import Gaia
        self.Gaia = Gaia
        Gaia.ROW_LIMIT = -1
        user, pw = os.environ.get("GAIA_USER"), os.environ.get("GAIA_PASS")
        if login and not user:
            from getpass import getpass
            user, pw = input("Gaia username: "), getpass("Gaia password: ")
        if user and pw:
            try:
                Gaia.login(user=user, password=pw)
                log.info("Logged in to the Gaia archive.")
            except Exception as exc:                   # noqa: BLE001
                note(f"Gaia login failed ({exc}); continuing anonymously")

    resets = 0

    def reset_auth(self):
        """A 401 means the login cookie held by this Python session is stale.

        Gaia.logout() does NOT delete that cookie client-side, so every later request keeps
        sending it and keeps failing. Instead, throw the old client away and build a new one.
        1st 401: fresh anonymous client.  2nd 401: fresh client + a real login.  3rd: give up
        with a clear message instead of looping.
        """
        from astroquery.gaia import GaiaClass
        self.resets += 1
        if self.resets > 2:
            raise PermissionError(
                "The Gaia archive keeps rejecting the request (401) even with a fresh connection. "
                "Restart the notebook kernel, then run with --login (or set GAIA_USER/GAIA_PASS). "
                "If it still fails, check gea.esac.esa.int for archive notices or password expiry.")
        try:
            self.Gaia.logout()                         # tell the server; harmless if it fails
        except Exception as exc:                       # noqa: BLE001
            log.debug(f"logout raised (ignored): {exc}")
        self.Gaia = GaiaClass()                        # brand-new connection, no stale cookie
        self.Gaia.ROW_LIMIT = -1
        if self.resets == 1:
            note("Gaia login was stale (401): discarded the old connection, retrying anonymously.")
            return
        user, pw = os.environ.get("GAIA_USER"), os.environ.get("GAIA_PASS")
        if not user:
            from getpass import getpass
            user, pw = input("Gaia username: "), getpass("Gaia password: ")
        self.Gaia.login(user=user, password=pw)
        note("Anonymous access was rejected (401): created a fresh connection and logged in again.")

    def columns(self, table: str) -> list[str]:
        meta = self.Gaia.load_table(table)
        if meta is None:
            raise SchemaError(f"table {table} not found")
        # ruwe is a column of gaiadr3.gaia_source itself. (The old code joined a separate
        # "gaiadr3.ruwe" table, which does not exist: the join failed with HTTP 500 and the
        # RUWE quality cut was silently skipped.)
        return [c.name for c in meta.columns]

    def _run(self, adql: str) -> pd.DataFrame:
        log.info(f"  ADQL: {adql}")
        return self.Gaia.launch_job_async(adql).get_results().to_pandas()

    def cone(self, table, cols, ra, dec, radius, require_rv=True) -> pd.DataFrame:
        circle = f"CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {radius:.4f})"
        rv = " AND g.radial_velocity IS NOT NULL" if require_rv else ""
        sel = ", ".join(f"g.{c}" for c in cols)
        return self._run(f"SELECT {sel} FROM {table} AS g "
                         f"WHERE 1=CONTAINS(POINT('ICRS', g.ra, g.dec), {circle}){rv}")


class DemoBackend:
    """Synthetic stand-in. Fails once with a fake 429 and lacks 'ruwe' to exercise the self-correction."""

    def __init__(self, seed=42):
        self.rng = np.random.default_rng(seed)
        self.calls = 0

    def reset_auth(self):
        self.logged_out = True
        note("Gaia login had expired (401): logged out and retrying anonymously (simulated).")

    def columns(self, table: str) -> list[str]:
        return [c for c in DESIRED_COLS if c != "ruwe"]

    def cone(self, table, cols, ra, dec, radius, require_rv=True) -> pd.DataFrame:
        self.calls += 1
        if self.calls == 1:
            raise RuntimeError("429 Too Many Requests (simulated)")
        if self.calls == 2 and not getattr(self, "logged_out", False):
            raise RuntimeError("Error 401: HTTP Status 401 - Unauthorized. Credentials expiration (simulated)")
        rng = self.rng
        n = int(5000 * radius ** 2)
        rr = radius * np.sqrt(rng.uniform(size=n))
        th = rng.uniform(0, 2 * np.pi, n)
        rav = ra + rr * np.cos(th) / np.cos(np.radians(dec))
        decv = dec + rr * np.sin(th)
        v = rng.normal(-5, 45, n)
        # a few injected stars at the Wow! helio velocity (-84 km/s) close to the two fields
        extra = []
        for fc in FIELDS.values():
            for _ in range(5):
                extra.append((fc.ra.deg + rng.normal(0, 0.15), fc.dec.deg + rng.normal(0, 0.15),
                              rng.normal(-84, 5)))
        e = np.array(extra)
        rav, decv, v = np.r_[rav, e[:, 0]], np.r_[decv, e[:, 1]], np.r_[v, e[:, 2]]
        m = len(rav)
        dist_pc = np.exp(rng.uniform(np.log(300), np.log(8000), m))
        plx_err = rng.uniform(0.02, 0.12, m)
        df = pd.DataFrame({
            "source_id": np.arange(m, dtype="int64") + 4_000_000_000_000_000_000,
            "ra": rav, "dec": decv,
            "parallax": 1000 / dist_pc + rng.normal(0, 1, m) * plx_err,
            "parallax_error": plx_err,
            "pmra": rng.normal(0, 4, m), "pmdec": rng.normal(-5, 4, m),
            "radial_velocity": v + rng.normal(0, 2, m),
            "radial_velocity_error": rng.uniform(0.5, 6, m),
            "phot_g_mean_mag": rng.uniform(10, 14.5, m),
            # diffuse high-latitude dust, like the real field (A0 ~ 0.3 mag)
            "azero_gspphot": rng.gamma(2.0, 0.17, m),
            "teff_gspphot": rng.normal(5300, 700, m),
            "distance_gspphot": dist_pc * rng.normal(1, 0.1, m),
        })
        df["ag_gspphot"] = 0.83 * df["azero_gspphot"]
        return df[[c for c in cols if c in df.columns]]


def fetch_gaia(backend, cfg: Config, radius: float, center: SkyCoord):
    """Query with caching, table fallback (DR4 -> DR3), optional-column dropping, back-off."""
    def cache_path(tab):
        return cfg.cache / f"gaia_{tab.replace('.', '_')}_r{radius:.2f}_{CACHE_VERSION}.csv"

    for tab in cfg.gaia_tables:
        cache = cache_path(tab)
        if cache.exists() and not cfg.refresh:
            log.info(f"Using cached Gaia result: {cache}")
            return pd.read_csv(cache, dtype={"source_id": "int64"}), tab

    state = {"tables": list(cfg.gaia_tables), "avail": {}}

    def attempt():
        tab = state["tables"][0]
        if tab not in state["avail"]:
            state["avail"][tab] = backend.columns(tab)
        avail = state["avail"][tab]
        missing_req = [c for c in REQUIRED_COLS if c not in avail]
        if missing_req:
            raise SchemaError(f"{tab}: required columns missing: {missing_req}")
        cols = [c for c in DESIRED_COLS if c in avail]
        dropped = [c for c in DESIRED_COLS if c not in avail]
        if dropped:
            note(f"{tab}: optional columns not available, dropped: {dropped}")
        df = backend.cone(tab, cols, center.ra.deg, center.dec.deg, radius)
        return df, tab

    def on_schema(exc):
        if len(state["tables"]) > 1:
            bad = state["tables"].pop(0)
            note(f"table {bad} unusable ({exc}); falling back to {state['tables'][0]}")
        else:
            raise exc

    df, tab = with_retries(attempt, cfg, "Gaia query", on_schema, on_auth=lambda e: backend.reset_auth())
    cache = cache_path(tab)
    df.to_csv(cache, index=False)
    log.info(f"Gaia query OK: {len(df)} rows from {tab} (cached to {cache})")
    return df, tab


# --------------------------------------------------------------------------------------
# Stage 1: Gaia analysis
# --------------------------------------------------------------------------------------
def prepare_gaia(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    coords = SkyCoord(ra=df["ra"].values * u.deg, dec=df["dec"].values * u.deg, frame="icrs")
    gal = coords.galactic
    l, b = gal.l.rad, gal.b.rad
    U, V, W = SOLAR_UVW
    df["l"], df["b"] = gal.l.deg, gal.b.deg
    df["v_lsr"] = (df["radial_velocity"] + U * np.cos(l) * np.cos(b)
                   + V * np.sin(l) * np.cos(b) + W * np.sin(b))
    df["plx_snr"] = df["parallax"] / df["parallax_error"]
    return df


def add_distances(df: pd.DataFrame, cfg: Config) -> pd.DataFrame:
    ok = df["plx_snr"] > cfg.plx_snr_min
    df["dist_pc"] = np.where(ok, 1000.0 / df["parallax"], np.nan)
    coords = SkyCoord(ra=df["ra"].values * u.deg, dec=df["dec"].values * u.deg, frame="icrs")
    for name, fc in FIELDS.items():
        df[f"sep_{name}"] = fc.separation(coords).deg
    return df


def lsr_offset(coord: SkyCoord) -> float:
    """v_LSR - v_helio (km/s) toward a direction, with the same solar motion as prepare_gaia."""
    g = coord.galactic
    l, b = g.l.rad, g.b.rad
    U, V, W = SOLAR_UVW
    return float(U * np.cos(l) * np.cos(b) + V * np.sin(l) * np.cos(b) + W * np.sin(b))


def frame_check(cfg: Config) -> list[dict]:
    """Gaia radial_velocity is heliocentric (barycentric); the Wow! target velocity is LSR.

    The pipeline compares both in the LSR frame. As a check, convert the published
    heliocentric Wow! velocity to LSR at each field: it must agree with the LSR value.
    """
    rows = []
    for name, fc in FIELDS.items():
        off = lsr_offset(fc)
        v_from_helio = cfg.v_target_helio + off
        rows.append(dict(field=name, lsr_minus_helio_kms=off,
                         wow_helio_kms=cfg.v_target_helio, wow_helio_to_lsr_kms=v_from_helio,
                         wow_lsr_kms=cfg.v_target,
                         difference_kms=v_from_helio - cfg.v_target,
                         consistent=bool(abs(v_from_helio - cfg.v_target)
                                         <= np.hypot(cfg.v_target_err, cfg.v_target_helio_err))))
    return rows


def match_halfwidth(err: np.ndarray, cfg: Config, v_sys: float = 0.0) -> np.ndarray:
    """Half-width of the velocity match for each star.

    overlap: the star's 1-sigma interval [v - err, v + err] overlaps the Wow! interval
             [vt - err_wow, vt + err_wow], each widened by v_sys (systematics), i.e.
             |v - vt| <= err + err_wow + v_sys
    window:  a fixed |v - vt| < v_tol (the original method)
    """
    err = np.asarray(err, float)
    if cfg.match == "window":
        return np.full(err.shape, cfg.v_tol)
    return err + cfg.v_target_err + v_sys


def overlap_stats(v: np.ndarray, err: np.ndarray, vt: float, half: np.ndarray) -> dict:
    """Observed vs expected number of matches when each star has its own half-width.

    expected = sum over stars of the probability that a star drawn from the Gaussian
    core of the velocity distribution falls within its own +/- half-width of vt.
    """
    ok = np.isfinite(v) & np.isfinite(half)
    v, err, half = v[ok], err[ok], half[ok]
    out = dict(n=len(v), mean=np.nan, median=np.nan, std=np.nan, observed=0,
               expected=np.nan, p_excess=np.nan, median_halfwidth=np.nan)
    if len(v) < 10:
        return out
    mean, med, std = sigma_clipped_stats(v, sigma=3, maxiters=5)
    expected = float(np.sum(norm.cdf((vt + half - mean) / std) - norm.cdf((vt - half - mean) / std)))
    observed = int((np.abs(v - vt) <= half).sum())
    p = float(poisson.sf(observed - 1, expected)) if expected > 0 else np.nan
    out.update(mean=mean, median=med, std=std, observed=observed, expected=expected, p_excess=p,
               median_halfwidth=float(np.median(half)))
    return out


def velocity_stats(v: np.ndarray, vt: float, tol: float) -> dict:
    v = v[np.isfinite(v)]
    out = dict(n=len(v), mean=np.nan, median=np.nan, std=np.nan, observed=0,
               expected=np.nan, p_excess=np.nan)
    if len(v) < 10:
        return out
    mean, med, std = sigma_clipped_stats(v, sigma=3, maxiters=5)
    lo, hi = vt - tol, vt + tol
    expected = len(v) * (norm.cdf((hi - mean) / std) - norm.cdf((lo - mean) / std))
    observed = int(((v > lo) & (v < hi)).sum())
    p = float(poisson.sf(observed - 1, expected)) if expected > 0 else np.nan
    out.update(mean=mean, median=med, std=std, observed=observed, expected=expected, p_excess=p)
    return out


def stage_gaia(cfg: Config, attempt: int, results: dict):
    scale = 1.0 if attempt == 1 else 0.5
    if scale != 1.0:
        note("Gaia stage retry: using HALF-size radii to reduce load")
    radii = [r * scale for r in cfg.radii_deg]
    center = field_midpoint()
    sep_max = max(center.separation(fc).deg for fc in FIELDS.values())
    q_radius = max(radii) + sep_max + 0.05
    log.info(f"Field centre RA={center.ra.deg:.4f} Dec={center.dec.deg:.4f}; query radius {q_radius:.2f} deg")

    backend = DemoBackend() if cfg.demo else ArchiveBackend(cfg.login)
    df, table = fetch_gaia(backend, cfg, q_radius, center)
    df = df.dropna(subset=["radial_velocity", "parallax", "parallax_error"])
    df = add_distances(prepare_gaia(df), cfg)
    log.info(f"{len(df)} stars with radial velocities (table {table})")

    have_ruwe = "ruwe" in df.columns
    q = df["radial_velocity_error"] < cfg.rv_err_max
    if have_ruwe:
        q &= df["ruwe"] < cfg.ruwe_max
    else:
        note("no 'ruwe' column: RUWE cut skipped")
    good = df[q].copy()
    log.info(f"Quality cuts: {len(df)} -> {len(good)} stars "
             f"(rv_err<{cfg.rv_err_max} km/s{', RUWE<%.1f' % cfg.ruwe_max if have_ruwe else ''})")

    sepcols = [f"sep_{n}" for n in FIELDS]

    # Frame check: Gaia v_r is heliocentric, the Wow! velocity is LSR; both are compared in LSR.
    frames = frame_check(cfg)
    for fr in frames:
        log.info(f"  frame check {fr['field']}: v_LSR - v_helio = {fr['lsr_minus_helio_kms']:+.2f} km/s; "
                 f"Wow! {fr['wow_helio_kms']:.0f} km/s (helio) -> {fr['wow_helio_to_lsr_kms']:.2f} km/s (LSR) "
                 f"vs {fr['wow_lsr_kms']:.0f} +/- {cfg.v_target_err:.0f} km/s published: "
                 f"{'consistent' if fr['consistent'] else 'INCONSISTENT'}")
        if not fr["consistent"]:
            note(f"Wow! heliocentric and LSR velocities disagree at {fr['field']}: check the frames")

    within = good[sepcols].min(axis=1) <= max(radii)
    near = good[good[sepcols].min(axis=1) <= min(radii)]
    good = good.copy()
    good["dv_from_wow"] = good["v_lsr"] - cfg.v_target
    good["z_from_wow"] = good["dv_from_wow"] / np.hypot(good["radial_velocity_error"], cfg.v_target_err)
    tol = cfg.v_tol
    sys_levels = list(cfg.v_sys) if cfg.match == "overlap" else [0.0]
    if cfg.match == "window":
        sel = near.iloc[0:0]
        for mult in (1.0, 1.5, 2.0, 3.0):              # self-correcting: widen window if too few
            tol = cfg.v_tol * mult
            sel = near[np.abs(near["v_lsr"] - cfg.v_target) < tol]
            log.info(f"  window +/-{tol:.1f} km/s around {cfg.v_target:.0f}: {len(sel)} stars within {min(radii):.1f} deg")
            if len(sel) >= cfg.min_candidates:
                break
            if mult < 3.0:
                note(f"only {len(sel)} candidates with +/-{tol:.1f} km/s; widening window")
        good["match_halfwidth"] = tol
    else:
        log.info(f"  overlap match: |v_LSR - ({cfg.v_target:.0f})| <= sigma_Gaia + {cfg.v_target_err:.1f} km/s"
                 f" + sigma_sys, sigma_sys in {sys_levels} km/s")
    for vs in sys_levels:
        half = match_halfwidth(good["radial_velocity_error"].values, cfg, vs)
        good[f"match_sys{vs:g}"] = np.abs(good["dv_from_wow"].values) <= half
        if cfg.match == "overlap" and vs == sys_levels[0]:
            good["match_halfwidth"] = half
    primary = f"match_sys{sys_levels[0]:g}"
    if cfg.match == "window":
        good[primary] = np.abs(good["dv_from_wow"]) < tol
    cands = good[within & good[primary]].copy()

    # Beam-level counts: stars inside the 8' x 40' Big Ear beam ellipses, for both position sets.
    gc = SkyCoord(ra=good["ra"].values * u.deg, dec=good["dec"].values * u.deg)
    beam_rows = []
    for label, fields in (("pipeline", FIELDS), ("mendez2025", FIELDS_REVISED)):
        inb = np.zeros(len(good), bool)
        for fc in fields.values():
            dra = (gc.ra - fc.ra).wrap_at(180 * u.deg).deg * np.cos(fc.dec.rad) * 60
            ddec = (gc.dec - fc.dec).deg * 60
            inb |= (dra / (BIGEAR_BEAM_ARCMIN[0] / 2)) ** 2 + (ddec / (BIGEAR_BEAM_ARCMIN[1] / 2)) ** 2 <= 1
        row = dict(positions=label, n_good_in_beams=int(inb.sum()))
        for vs in sys_levels:
            row[f"n_match_sys{vs:g}"] = int((inb & good[f"match_sys{vs:g}"].values).sum())
        beam_rows.append(row)
    beams = pd.DataFrame(beam_rows)
    log.info("\nStars in the Big Ear beams matching the Wow! velocity:\n" + beams.to_string(index=False))
    beams.to_csv(cfg.tables / "gaia_beam_matches.csv", index=False)
    cands = cands.sort_values("dv_from_wow", key=np.abs)

    rows = []
    for name in FIELDS:
        for r in radii:
            m = good[f"sep_{name}"] <= r
            v = good.loc[m, "v_lsr"].values
            if cfg.match == "window":
                rows.append(dict(field=name, radius_deg=r, v_sys=0.0, **velocity_stats(v, cfg.v_target, tol)))
                continue
            e = good.loc[m, "radial_velocity_error"].values
            for vs in sys_levels:
                rows.append(dict(field=name, radius_deg=r, v_sys=vs,
                                 **overlap_stats(v, e, cfg.v_target, match_halfwidth(e, cfg, vs))))
    stats = pd.DataFrame(rows)
    log.info("\nVelocity statistics (sigma-clipped Gaussian core; p_excess = Poisson P(N>=observed)):\n"
             + stats.round(4).to_string(index=False))
    log.info("NOTE: Galactic velocity tails are not Gaussian, so p_excess is a descriptive indicator, "
             "NOT a detection significance.")
    by_sys = {f"{vs:g}": int((within & good[f"match_sys{vs:g}"]).sum()) for vs in sys_levels}
    if cfg.match == "overlap":
        log.info(f"Candidates within {max(radii):.1f} deg by systematic widening (km/s -> stars): {by_sys}")

    d = cands["dist_pc"].dropna()
    cand_summary = dict(n_candidates=len(cands), match=cfg.match,
                        v_target=cfg.v_target, v_target_err=cfg.v_target_err,
                        tol_used=tol if cfg.match == "window" else None,
                        n_by_v_sys=by_sys if cfg.match == "overlap" else None,
                        median_match_halfwidth=float(cands["match_halfwidth"].median()) if len(cands) else np.nan,
                        n_with_good_distance=int(d.size),
                        median_dist_pc=float(d.median()) if d.size else np.nan,
                        min_dist_pc=float(d.min()) if d.size else np.nan,
                        max_dist_pc=float(d.max()) if d.size else np.nan)
    log.info(f"\nCandidates: {cand_summary}")
    if len(cands):
        show = ["source_id", "ra", "dec", "v_lsr", "radial_velocity_error", "z_from_wow", "parallax",
                "parallax_error", "dist_pc", "phot_g_mean_mag"]
        log.info("\n" + cands[show].head(15).round(3).to_string(index=False))

    stats.to_csv(cfg.tables / "gaia_field_stats.csv", index=False)
    cands.to_csv(cfg.tables / "gaia_candidates.csv", index=False)
    try:
        Table.from_pandas(cands).write(cfg.tables / "gaia_candidates.fits", overwrite=True)
    except Exception as exc:                           # noqa: BLE001
        log.warning(f"FITS export skipped: {exc}")

    # Ice targets: every good star near either field, WHATEVER its own velocity. Ice absorbs
    # in front of the star, so the star's radial velocity is irrelevant to the ice.
    # (These are still stars with a Gaia RV, i.e. bright, G <~ 15: good SPHEREx S/N.)
    targets = good[good[sepcols].min(axis=1) <= max(radii)].copy()
    tcols = [c for c in ["source_id", "ra", "dec", "pmra", "pmdec", "l", "b", "phot_g_mean_mag",
                         "v_lsr", "dist_pc",
                         "distance_gspphot", "azero_gspphot", "ag_gspphot", "teff_gspphot", *sepcols]
             if c in targets.columns]
    targets[tcols].to_csv(cfg.tables / "ice_targets.csv", index=False)
    log.info(f"Ice targets (any velocity, within {max(radii):.1f} deg of a field): {len(targets)} stars "
             f"-> {cfg.tables / 'ice_targets.csv'}")

    pd.DataFrame(frames).to_csv(cfg.tables / "velocity_frame_check.csv", index=False)
    plot_gaia_hist(good, stats, cfg, radii, tol)
    plot_gaia_sky(good, cands, cfg, radii)
    plot_gaia_distance(good, cands, cfg)
    results["stats"]["gaia"] = dict(table=table, n_total=len(df), n_good=len(good),
                                    ruwe_cut_applied=have_ruwe, n_ice_targets=len(targets),
                                    candidates=cand_summary, field_stats=stats.to_dict("records"),
                                    frame_check=frames, beam_matches=beams.to_dict("records"))
    return dict(good=good, cands=cands, targets=targets, radii=radii,
                tol=tol if cfg.match == "window" else cfg.v_tol)


@safe_plot
def plot_gaia_hist(good, stats, cfg, radii, tol):
    names = list(FIELDS)
    fig, axes = plt.subplots(len(names), len(radii), figsize=(5.5 * len(radii), 3.8 * len(names)),
                             squeeze=False)
    for i, name in enumerate(names):
        for j, r in enumerate(radii):
            ax = axes[i, j]
            v = good.loc[good[f"sep_{name}"] <= r, "v_lsr"].values
            bins = np.linspace(-200, 200, 101)
            ax.hist(v, bins=bins, color="0.6", log=True)
            row = stats[(stats.field == name) & np.isclose(stats.radius_deg, r)].iloc[0]  # first v_sys level
            if np.isfinite(row["std"]):
                x = np.linspace(-200, 200, 400)
                ax.plot(x, len(v) * (bins[1] - bins[0]) * norm.pdf(x, row["mean"], row["std"]),
                        "b-", lw=1, label="Gaussian core")
            if cfg.match == "window":
                ax.axvspan(cfg.v_target - tol, cfg.v_target + tol, color="red", alpha=0.15)
            else:                                      # Wow! +/- its error, and + median Gaia error
                hw = float(row.get("median_halfwidth", np.nan))
                ax.axvspan(cfg.v_target - cfg.v_target_err, cfg.v_target + cfg.v_target_err,
                           color="red", alpha=0.25, label=f"Wow! +/-{cfg.v_target_err:g} km/s")
                if np.isfinite(hw):
                    ax.axvspan(cfg.v_target - hw, cfg.v_target + hw, color="red", alpha=0.10,
                               label=f"median match +/-{hw:.1f} km/s")
            ax.axvline(cfg.v_target, color="red", label=f"Wow! {cfg.v_target:.0f} km/s")
            ax.set_ylim(bottom=0.5)
            ax.set_title(f"{name}, r<{r:.1f} deg  (N={len(v)}, obs={int(row['observed'])}, "
                         f"exp={row['expected']:.1f})", fontsize=9)
            ax.set_xlabel("v_LSR (km/s)")
            ax.set_ylabel("stars")
            ax.legend(fontsize=7)
    save_fig(fig, cfg.figs / "gaia_velocity_histograms.png")


@safe_plot
def plot_gaia_sky(good, cands, cfg, radii):
    fig, ax = plt.subplots(figsize=(8, 7))
    ax.scatter(good["ra"], good["dec"], s=1, c="0.75", label="Gaia stars (RV, good quality)")
    if len(cands):
        sc = ax.scatter(cands["ra"], cands["dec"], s=45, c=cands["v_lsr"], cmap="coolwarm",
                        edgecolor="k", zorder=5, label="candidates")
        fig.colorbar(sc, ax=ax, label="v_LSR (km/s)")
    for name, fc in FIELDS.items():
        dec = fc.dec.deg
        ax.plot(fc.ra.deg, dec, "*", ms=16, color="gold", mec="k", zorder=6)
        ax.annotate(name, (fc.ra.deg, dec), xytext=(5, -14), textcoords="offset points", fontsize=8)
        ax.add_patch(Ellipse((fc.ra.deg, dec), BIGEAR_BEAM_ARCMIN[0] / 60 / np.cos(np.radians(dec)),
                             BIGEAR_BEAM_ARCMIN[1] / 60, fill=False, ec="gold", lw=1.5, zorder=6))
        for r in radii:
            ax.add_patch(Ellipse((fc.ra.deg, dec), 2 * r / np.cos(np.radians(dec)), 2 * r,
                                 fill=False, ls="--", ec="C0", lw=0.7))
    ax.invert_xaxis()
    ax.set_xlabel("RA (deg)")
    ax.set_ylabel("Dec (deg)")
    ax.set_title("Wow! candidate fields: Gaia candidates (dashed circles = analysis radii)")
    ax.legend(loc="upper right", fontsize=8)
    save_fig(fig, cfg.figs / "gaia_sky_candidates.png")


@safe_plot
def plot_gaia_distance(good, cands, cfg):
    g = good.dropna(subset=["dist_pc"])
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.scatter(g["dist_pc"], g["v_lsr"], s=2, c="0.7", label=f"parallax S/N>{cfg.plx_snr_min:.0f}")
    c = cands.dropna(subset=["dist_pc"])
    if len(c):
        ax.scatter(c["dist_pc"], c["v_lsr"], s=40, c="r", edgecolor="k", label="candidates")
    ax.axhline(cfg.v_target, color="r", ls=":")
    ax.set_xscale("log")
    ax.set_xlabel("distance (pc)")
    ax.set_ylabel("v_LSR (km/s)")
    ax.legend()
    ax.set_title("Velocity vs distance")
    save_fig(fig, cfg.figs / "gaia_velocity_vs_distance.png")


# --------------------------------------------------------------------------------------
# Stage 2: HI cube
# --------------------------------------------------------------------------------------
@dataclass
class HICube:
    vel: np.ndarray            # km/s
    data: np.ndarray           # (nv, ny, nx), K
    wcs: WCS                   # 2-D celestial WCS of the cut-out
    frame: str                 # 'galactic' or 'icrs'
    pix_deg: tuple

    def lonlat(self, coord: SkyCoord):
        if self.frame == "galactic":
            c = coord.galactic
            return c.l.deg, c.b.deg
        c = coord.icrs
        return c.ra.deg, c.dec.deg

    def pix(self, coord: SkyCoord):
        lon, lat = self.lonlat(coord)
        x, y = self.wcs.wcs_world2pix(lon, lat, 0)
        return np.asarray(x, float), np.asarray(y, float)

    def spectrum(self, coord: SkyCoord, radius_arcmin: float):
        x, y = self.pix(coord)
        x, y = float(x), float(y)
        ny, nx = self.data.shape[1:]
        yy, xx = np.mgrid[0:ny, 0:nx]
        lat0 = float(self.lonlat(coord)[1])
        r = np.hypot((xx - x) * self.pix_deg[0] * np.cos(np.radians(lat0)),
                     (yy - y) * self.pix_deg[1]) * 60
        m = r <= radius_arcmin
        if not m.any():
            m = r <= r.min() + 1e-9
        return np.nanmean(self.data[:, m], axis=1)

    def moment0(self, vlo, vhi):
        sel = (self.vel >= vlo) & (self.vel <= vhi)
        dv = abs(np.median(np.diff(self.vel)))
        return np.nansum(self.data[sel], axis=0) * dv, int(sel.sum())

    def value_at(self, coords: SkyCoord, v: np.ndarray):
        x, y = self.pix(coords)
        ny, nx = self.data.shape[1:]
        out = np.full(len(v), np.nan)
        for k in range(len(v)):
            xi, yi = int(round(x[k])), int(round(y[k]))
            if 0 <= xi < nx and 0 <= yi < ny and self.vel.min() <= v[k] <= self.vel.max():
                out[k] = self.data[int(np.argmin(np.abs(self.vel - v[k]))), yi, xi]
        return out


def load_hi_subcube(path: str, center: SkyCoord, half_deg: float, vrange=(-250.0, 150.0)) -> HICube:
    """Read only a small spatial/velocity box of a (possibly huge) HI cube."""
    with fits.open(path, memmap=True) as hdul:
        hdu = next((h for h in hdul if h.is_image and h.header.get("NAXIS", 0) >= 3), None)
        if hdu is None:
            raise ValueError(f"{path}: no 3-D image HDU found")
        hdr = hdu.header
        naxis = hdr["NAXIS"]
        ctypes = [str(hdr.get(f"CTYPE{i}", "")) for i in range(1, naxis + 1)]
        i_lon = next(i for i, c in enumerate(ctypes) if c[:4] in ("GLON", "RA--"))
        i_lat = next(i for i, c in enumerate(ctypes) if c[:4] in ("GLAT", "DEC-"))
        i_vel = next(i for i, c in enumerate(ctypes) if c[:4] in ("VRAD", "VELO", "VOPT", "FELO"))
        frame = "galactic" if ctypes[i_lon].startswith("GLON") else "icrs"
        if str(hdr.get("BUNIT", "K")).strip().upper() not in ("K", "KELVIN"):
            note(f"HI cube BUNIT is {hdr.get('BUNIT')}, not K; N(HI) values may be wrong")

        nv = hdr[f"NAXIS{i_vel + 1}"]
        cr, cd, cp = (hdr[f"{k}{i_vel + 1}"] for k in ("CRVAL", "CDELT", "CRPIX"))
        vel = cr + (np.arange(nv) + 1 - cp) * cd
        unit = str(hdr.get(f"CUNIT{i_vel + 1}", "")).strip().lower()
        vel = vel * (1e-3 if unit in ("m/s", "m s-1") or (unit == "" and abs(cd) > 50) else 1.0)

        w2 = WCS(hdr).celestial
        sx, sy = proj_plane_pixel_scales(w2)
        lon0, lat0 = ((center.galactic.l.deg, center.galactic.b.deg) if frame == "galactic"
                      else (center.ra.deg, center.dec.deg))
        x0f, y0f = w2.wcs_world2pix(lon0, lat0, 0)
        hx = int(np.ceil(half_deg / min(sx * np.cos(np.radians(lat0)), sy))) + 2
        hy = int(np.ceil(half_deg / sy)) + 2
        nx, ny = hdr[f"NAXIS{i_lon + 1}"], hdr[f"NAXIS{i_lat + 1}"]
        x0, x1 = max(0, int(x0f) - hx), min(nx, int(x0f) + hx)
        y0, y1 = max(0, int(y0f) - hy), min(ny, int(y0f) + hy)
        if x1 <= x0 or y1 <= y0:
            raise ValueError("requested field lies outside this HI cube")
        ch = np.where((vel >= vrange[0]) & (vel <= vrange[1]))[0]
        if ch.size == 0:
            raise ValueError("cube has no channels in the requested velocity range")
        v0, v1 = int(ch.min()), int(ch.max()) + 1

        slicer = [slice(None)] * naxis
        for i in range(naxis):
            if i not in (i_lon, i_lat, i_vel):
                slicer[naxis - 1 - i] = 0              # e.g. Stokes axis
        slicer[naxis - 1 - i_lon] = slice(x0, x1)
        slicer[naxis - 1 - i_lat] = slice(y0, y1)
        slicer[naxis - 1 - i_vel] = slice(v0, v1)
        try:
            arr = np.asarray(hdu.section[tuple(slicer)], dtype=float)
        except Exception:                              # noqa: BLE001
            arr = np.asarray(hdu.data[tuple(slicer)], dtype=float)
        # remaining array axes are those of (lon, lat, vel) ordered by FITS-to-numpy reversal
        axes_np = sorted([("lon", naxis - 1 - i_lon), ("lat", naxis - 1 - i_lat),
                          ("vel", naxis - 1 - i_vel)], key=lambda t: t[1])
        names = [n for n, _ in axes_np if True]
        # drop collapsed (integer-indexed) axes: only the three kept axes remain in arr
        arr = np.moveaxis(arr, [names.index("vel"), names.index("lat"), names.index("lon")], [0, 1, 2])
        sub_wcs = w2[y0:y1, x0:x1]
    log.info(f"HI cube loaded: {arr.shape} (v,y,x), v = {vel[v0]:.1f}..{vel[v1 - 1]:.1f} km/s, frame={frame}")
    return HICube(vel=vel[v0:v1], data=arr, wcs=sub_wcs, frame=frame, pix_deg=(sx, sy))


def make_demo_hi(cfg: Config) -> str:
    """Synthetic galactic CAR cube with a faint narrow cloud at -74 km/s near the field."""
    rng = np.random.default_rng(1)
    mid = field_midpoint().galactic
    n, scale = 120, 0.1
    vel = np.arange(-250, 150, 1.29)
    xx, yy = np.meshgrid(np.arange(n), np.arange(n))
    lon = mid.l.deg + (xx - n / 2) * scale
    lat = mid.b.deg + (yy - n / 2) * scale
    cube = rng.normal(0, 0.08, (len(vel), n, n))
    main = 30 + 10 * np.sin(lon / 2) * np.cos(lat / 3)
    cube += main[None] * np.exp(-0.5 * ((vel[:, None, None] - 0) / 9) ** 2)
    cloud = np.exp(-0.5 * (((lon - (mid.l.deg + 0.2)) ** 2 + (lat - (mid.b.deg - 0.1)) ** 2) / 0.25 ** 2))
    cube += 1.6 * cloud[None] * np.exp(-0.5 * ((vel[:, None, None] + 74) / 1.6) ** 2)
    hdr = fits.Header()
    hdr["CTYPE1"], hdr["CRVAL1"], hdr["CRPIX1"], hdr["CDELT1"] = "GLON-CAR", mid.l.deg, n / 2 + 1, scale
    hdr["CTYPE2"], hdr["CRVAL2"], hdr["CRPIX2"], hdr["CDELT2"] = "GLAT-CAR", mid.b.deg, n / 2 + 1, scale
    hdr["CTYPE3"], hdr["CUNIT3"] = "VELO-LSR", "m/s"
    hdr["CRVAL3"], hdr["CRPIX3"], hdr["CDELT3"] = vel[0] * 1e3, 1, 1.29e3
    hdr["BUNIT"] = "K"
    path = cfg.cache / "demo_hi_cube.fits"
    fits.PrimaryHDU(cube.astype("float32"), hdr).writeto(path, overwrite=True)
    return str(path)


def stage_hi(cfg: Config, attempt: int, results: dict, gaia):
    path = cfg.hi_cube or (make_demo_hi(cfg) if cfg.demo else None)
    if not path or not Path(path).exists():
        log.warning("No HI cube supplied (--hi-cube path/to/HI4PI_or_GALFA_cube.fits): stage skipped.")
        return None
    half = max(cfg.radii_deg) + 0.8
    if attempt > 1:
        half *= 0.6
        note("HI stage retry: smaller cut-out")
    cube = with_retries(lambda: load_hi_subcube(path, field_midpoint(), half), cfg, "HI cube read")

    vt, tol = cfg.v_target, (gaia["tol"] if gaia else cfg.v_tol)
    dv = abs(np.median(np.diff(cube.vel)))
    quiet = (cube.vel < -150) | (cube.vel > 100)
    rows, specs = [], {}
    for name, fc in FIELDS.items():
        spec = cube.spectrum(fc, cfg.hi_beam_arcmin)
        rms = np.nanstd(spec[quiet]) if quiet.sum() >= 5 else np.nanstd(np.diff(spec)) / np.sqrt(2)
        pk, _ = find_peaks(spec, prominence=3 * rms)
        near_pk = pk[np.argmin(np.abs(cube.vel[pk] - vt))] if len(pk) else None
        tb_t = float(np.interp(vt, cube.vel, spec))
        win = (cube.vel >= vt - 5) & (cube.vel <= vt + 5)          # +/-5 km/s around Wow velocity
        nhi = 1.823e18 * np.nansum(spec[win]) * dv
        rows.append(dict(field=name, rms_K=rms, TB_at_vwow_K=tb_t, snr_at_vwow=tb_t / rms,
                         nearest_peak_v=float(cube.vel[near_pk]) if near_pk is not None else np.nan,
                         nearest_peak_TB=float(spec[near_pk]) if near_pk is not None else np.nan,
                         NHI_pm5kms_cm2=nhi, n_peaks=len(pk)))
        specs[name] = (spec, rms, pk)
    hi_stats = pd.DataFrame(rows)
    log.info("\nHI spectra at the candidate fields:\n" + hi_stats.to_string(index=False,
             float_format=lambda x: f"{x:.4g}"))
    hi_stats.to_csv(cfg.tables / "hi_field_stats.csv", index=False)

    if gaia is not None and len(gaia["cands"]):
        c = gaia["cands"]
        cc = SkyCoord(ra=c["ra"].values * u.deg, dec=c["dec"].values * u.deg)
        c["HI_TB_at_star_v_K"] = cube.value_at(cc, c["v_lsr"].values)
        c.to_csv(cfg.tables / "gaia_candidates.csv", index=False)
        ok = c["HI_TB_at_star_v_K"].dropna()
        if len(ok):
            log.info(f"HI brightness at each candidate star's own velocity: n={len(ok)}, "
                     f"median={ok.median():.3f} K, max={ok.max():.3f} K")
        gaia["cands"] = c

    plot_hi_spectra(cube, specs, cfg, vt, tol)
    plot_hi_map(cube, cfg, vt, tol, gaia)
    results["stats"]["hi"] = hi_stats.to_dict("records")
    return dict(cube=cube, stats=hi_stats)


@safe_plot
def plot_hi_spectra(cube, specs, cfg, vt, tol):
    fig, axes = plt.subplots(len(specs), 1, figsize=(8, 3.2 * len(specs)), sharex=True, squeeze=False)
    for ax, (name, (spec, rms, pk)) in zip(axes[:, 0], specs.items()):
        ax.plot(cube.vel, spec, "k", lw=1)
        ax.plot(cube.vel[pk], spec[pk], "v", color="C1", label="peaks (>3 rms prominence)")
        ax.axvline(vt, color="r", label=f"Wow! {vt:.0f} km/s")
        ax.axvspan(vt - tol, vt + tol, color="r", alpha=0.1)
        ax.axhline(3 * rms, color="b", ls=":", label="3 sigma")
        ax.set_ylabel("T_B (K)")
        ax.set_title(f"HI spectrum, {name} ({cfg.hi_beam_arcmin:.0f} arcmin radius)", fontsize=9)
        ax.legend(fontsize=7)
    axes[-1, 0].set_xlabel("v_LSR (km/s)")
    save_fig(fig, cfg.figs / "hi_spectra.png")


@safe_plot
def plot_hi_map(cube, cfg, vt, tol, gaia):
    m0, nch = cube.moment0(vt - tol, vt + tol)
    nhi = 1.823e18 * m0
    fig = plt.figure(figsize=(7.5, 6.5))
    ax = fig.add_subplot(111, projection=cube.wcs)
    im = ax.imshow(nhi, origin="lower", cmap="viridis")
    fig.colorbar(im, ax=ax, label=f"N(HI) in {vt - tol:.0f}..{vt + tol:.0f} km/s (cm$^{{-2}}$)")
    frame = cube.frame
    for name, fc in FIELDS.items():
        lon, lat = cube.lonlat(fc)
        ax.plot(lon, lat, "*", ms=15, color="gold", mec="k", transform=ax.get_transform(frame))
    if gaia is not None and len(gaia["cands"]):
        cc = SkyCoord(ra=gaia["cands"]["ra"].values * u.deg, dec=gaia["cands"]["dec"].values * u.deg)
        lon, lat = cube.lonlat(cc)
        ax.scatter(lon, lat, s=25, facecolor="none", edgecolor="r", transform=ax.get_transform(frame),
                   label="Gaia candidates")
        ax.legend(fontsize=8, loc="upper right")
    ax.set_title(f"HI gas at the Wow! velocity ({nch} channels)")
    ax.grid(color="w", alpha=0.3)
    save_fig(fig, cfg.figs / "hi_map_at_wow_velocity.png")


# --------------------------------------------------------------------------------------
# Stage 3: dust extinction -> is ice expected at all?
# --------------------------------------------------------------------------------------
def query_sfd(cfg: Config, half_deg: float) -> pd.DataFrame:
    """SFD dust map (IRSA) at each field and over a cut-out around it.

    The dust map integrates the WHOLE Galaxy along the line of sight, so its A_V is an upper
    bound on the extinction toward any star there (apart from clouds smaller than its ~6').
    A_V = 3.1 E(B-V), using the Schlafly & Finkbeiner (2011) recalibrated E(B-V) ("SandF").
    """
    from astroquery.ipac.irsa.irsa_dust import IrsaDust
    size = max(2.0, min(37.5, 2 * half_deg))           # IRSA accepts 2..37.5 deg
    rows = []
    for name, fc in FIELDS.items():
        t = with_retries(lambda fc=fc: IrsaDust.get_query_table(fc, radius=size * u.deg, section="ebv"),
                         cfg, f"SFD dust map {name}")
        g = fc.galactic
        rows.append(dict(field=name, l=g.l.deg, b=g.b.deg, cutout_deg=size,
                         ebv_SandF_centre=float(t["ext SandF ref"][0]),
                         ebv_SandF_mean=float(t["ext SandF mean"][0]),
                         ebv_SandF_max=float(t["ext SandF max"][0]),
                         AV_centre=3.1 * float(t["ext SandF ref"][0]),
                         AV_max=3.1 * float(t["ext SandF max"][0])))
    return pd.DataFrame(rows)


def stage_dust(cfg: Config, attempt: int, results: dict, gaia):
    if gaia is None or not len(gaia.get("targets", [])):
        log.warning("No Gaia targets: dust / ice-feasibility stage skipped.")
        return None
    t = gaia["targets"]
    if "azero_gspphot" not in t.columns:
        note("Gaia table has no azero_gspphot: per-star extinction unavailable, using the dust map only")
        a = pd.Series(dtype=float)
    else:
        a = t["azero_gspphot"].dropna()              # A0 = extinction at 541.4 nm, ~ A_V

    gaia_ext = dict(n_targets=len(t), n_with_A0=int(a.size))
    if a.size:
        p = np.percentile(a, [16, 50, 84, 95, 99])
        gaia_ext.update({f"A0_p{q}": float(v) for q, v in zip((16, 50, 84, 95, 99), p)})
        gaia_ext["A0_max"] = float(a.max())
        for band, thr in ICE_AV_THRESHOLD.items():
            gaia_ext[f"n_A0_above_{band}_threshold"] = int((a > thr).sum())
        tau = TAU_H2O_PER_AV * np.clip(a.values - ICE_AV_THRESHOLD["H2O"], 0, None)
        gaia_ext["predicted_tau_H2O_median"] = float(np.median(tau))
        gaia_ext["predicted_tau_H2O_max"] = float(tau.max())

    # Extinction vs distance: where along the line of sight does the dust sit?
    dcol = "distance_gspphot" if "distance_gspphot" in t.columns else "dist_pc"
    dist_rows = []
    if a.size:
        d = t.dropna(subset=["azero_gspphot", dcol])
        edges = [0, 500, 1000, 2000, 4000, np.inf]
        for lo, hi in zip(edges[:-1], edges[1:]):
            s = d.loc[(d[dcol] >= lo) & (d[dcol] < hi), "azero_gspphot"]
            dist_rows.append(dict(dist_lo_pc=lo, dist_hi_pc=hi, n=len(s),
                                  A0_median=float(s.median()) if len(s) else np.nan,
                                  A0_p84=float(s.quantile(0.84)) if len(s) else np.nan))
    dist_tab = pd.DataFrame(dist_rows)

    sfd = None
    if cfg.dust_map and not cfg.demo:
        try:
            sfd = query_sfd(cfg, max(cfg.radii_deg))
        except Exception as exc:                       # noqa: BLE001
            note(f"SFD dust-map query failed ({brief(exc, 120)}); using Gaia A0 only")
    av_ceiling = float(sfd["AV_max"].max()) if sfd is not None else np.nan

    # Verdict. Gaia GSP-Phot A0 has known outliers (it can trade Teff against extinction), so
    # stars above threshold only count if the dust map allows that much dust in the field.
    thr = ICE_AV_THRESHOLD["H2O"]
    n_hi = gaia_ext.get("n_A0_above_H2O_threshold", 0)
    map_allows = np.isnan(av_ceiling) or av_ceiling > thr
    if n_hi >= cfg.min_candidates and map_allows:
        verdict = (f"{n_hi} stars have A0 > {thr} mag: H2O ice is possible toward them. "
                   "An ice map is worth attempting.")
        feasible = True
    else:
        why = [f"median Gaia A0 = {gaia_ext.get('A0_p50', np.nan):.2f} mag"]
        if not np.isnan(av_ceiling):
            why.append(f"dust-map A_V <= {av_ceiling:.2f} mag over the whole field")
        if n_hi and not map_allows:
            why.append(f"the {n_hi} Gaia stars with A0 > {thr} are likely GSP-Phot outliers")
        verdict = (f"Extinction is far below the H2O-ice threshold (A_V ~ {thr} mag): "
                   + "; ".join(why) + ". Expect ice UPPER LIMITS, not an ice map.")
        feasible = False
    log.info("\nGaia GSP-Phot extinction of the ice targets:\n"
             + "\n".join(f"  {k}: {v:.3g}" if isinstance(v, float) else f"  {k}: {v}"
                         for k, v in gaia_ext.items()))
    if len(dist_tab):
        log.info("\nA0 vs distance:\n" + dist_tab.round(3).to_string(index=False))
    if sfd is not None:
        log.info("\nSFD dust map (A_V = 3.1 E(B-V)_SandF):\n" + sfd.round(3).to_string(index=False))
    log.info(f"\nICE FEASIBILITY: {verdict}")

    dist_tab.to_csv(cfg.tables / "extinction_vs_distance.csv", index=False)
    if sfd is not None:
        sfd.to_csv(cfg.tables / "sfd_dust_map.csv", index=False)
    plot_dust(t, cfg, sfd, dcol)
    results["stats"]["dust"] = dict(gaia_A0=gaia_ext, sfd=None if sfd is None else sfd.to_dict("records"),
                                    AV_ceiling_dust_map=av_ceiling, ice_feasible=feasible, verdict=verdict)
    return dict(feasible=feasible, verdict=verdict, av_ceiling=av_ceiling)


@safe_plot
def plot_dust(t, cfg, sfd, dcol):
    if "azero_gspphot" not in t.columns:
        return
    d = t.dropna(subset=["azero_gspphot"])
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))
    ax = axes[0]
    sc = ax.scatter(d["ra"], d["dec"], c=d["azero_gspphot"], s=4, cmap="inferno_r",
                    vmin=0, vmax=max(1.0, float(d["azero_gspphot"].quantile(0.99))))
    fig.colorbar(sc, ax=ax, label="Gaia A0 (mag)")
    for name, fc in FIELDS.items():
        ax.plot(fc.ra.deg, fc.dec.deg, "*", ms=15, color="gold", mec="k")
    ax.invert_xaxis()
    ax.set_xlabel("RA (deg)")
    ax.set_ylabel("Dec (deg)")
    ax.set_title("Extinction toward each ice target (Gaia GSP-Phot)")

    ax = axes[1]
    dd = d.dropna(subset=[dcol])
    ax.scatter(dd[dcol], dd["azero_gspphot"], s=2, c="0.5", label="Gaia stars")
    for band, thr in ICE_AV_THRESHOLD.items():
        ax.axhline(thr, ls="--", lw=1, color={"H2O": "C0", "CO2": "C2", "CO": "C3"}[band],
                   label=f"{band} ice threshold ~{thr} mag")
    if sfd is not None:
        ax.axhline(sfd["AV_max"].max(), color="k", lw=1.5,
                   label=f"dust-map A_V max in field ({sfd['AV_max'].max():.2f})")
    ax.set_xscale("log")
    ax.set_xlabel(f"distance (pc, {dcol})")
    ax.set_ylabel("A0 (mag)")
    ax.set_title("Extinction vs distance: is there enough dust for ice?")
    ax.legend(fontsize=7, loc="upper left")
    save_fig(fig, cfg.figs / "dust_extinction.png")


# --------------------------------------------------------------------------------------
# Stage 4: SPHEREx ice absorption
# --------------------------------------------------------------------------------------
def measure_band(wave, flux, err, band: dict) -> dict:
    nan = dict(tau=np.nan, tau_err=np.nan, sig=np.nan, ok=False)
    (c1, c2), core = band["cont"], band["core"]
    cm = ((wave >= c1[0]) & (wave <= c1[1])) | ((wave >= c2[0]) & (wave <= c2[1]))
    km = (wave >= core[0]) & (wave <= core[1])
    good = np.isfinite(flux) & (flux > 0)
    cm, km = cm & good, km & good
    side1 = ((wave >= c1[0]) & (wave <= c1[1]) & good).sum()
    side2 = ((wave >= c2[0]) & (wave <= c2[1]) & good).sum()
    if cm.sum() < 4 or km.sum() < 2 or side1 < 2 or side2 < 2:
        return nan                                     # a one-sided continuum is an extrapolation
    # Continuum = straight line in log(flux) vs log(wavelength) (a local power law). A plain
    # linear fit in flux biases tau high across wide windows because stellar spectra are convex.
    lw_c, lf_c = np.log(wave[cm]), np.log(flux[cm])
    if err is not None and np.all(np.isfinite(err[cm])) and np.all(err[cm] > 0):
        s_c = err[cm] / flux[cm]                       # fractional error = error in log(flux)
        coef, cov = np.polyfit(lw_c, lf_c, 1, w=1 / s_c, cov="unscaled")
        # If the continuum is not a clean power law (stellar features), the residuals exceed
        # the errors: inflate the continuum uncertainty by the reduced chi^2 (never shrink it).
        chi2r = np.sum(((lf_c - np.polyval(coef, lw_c)) / s_c) ** 2) / max(cm.sum() - 2, 1)
        cov = cov * max(1.0, chi2r)
        sig_pt = err[km] / np.clip(flux[km], 1e-12, None)
    else:                                              # no errors: scatter of the continuum fit
        coef, cov = np.polyfit(lw_c, lf_c, 1, cov=True)
        sig_pt = np.full(km.sum(), np.std(lf_c - np.polyval(coef, lw_c)))
    fc = np.exp(np.polyval(coef, np.log(wave[km])))
    tau = -np.log(np.clip(flux[km] / fc, 1e-6, None))
    tau_m = float(np.mean(tau))
    # Error of the mean tau = noise in the core points (independent) + error of the continuum
    # level under the core (fully correlated across core points, so it does not average down).
    # The old version used only the first term, which underestimates the error.
    stat = np.sqrt(np.sum(sig_pt ** 2)) / km.sum()
    jac = np.array([np.mean(np.log(wave[km])), 1.0])
    cont = float(np.sqrt(max(jac @ cov @ jac, 0.0)))
    tau_e = float(np.hypot(stat, cont))
    return dict(tau=tau_m, tau_err=tau_e, sig=tau_m / tau_e if tau_e > 0 else np.nan, ok=True)


def read_spectrum(path: Path):
    d = pd.read_csv(path)
    d.columns = [c.strip().lower() for c in d.columns]
    if "use" in d.columns:                     # spherex_extract.py marks outliers with use=0
        d = d[d["use"] == 1]
    d = d[np.isfinite(d["flux"])]
    w = d["wavelength_um"].values.astype(float)
    f = d["flux"].values.astype(float)
    e = d["flux_err"].values.astype(float) if "flux_err" in d.columns else None
    o = np.argsort(w)
    return w[o], f[o], (e[o] if e is not None else None)


def make_demo_spherex(cfg: Config, targets: pd.DataFrame) -> str:
    """Synthetic SPHEREx spectra: pure power laws, ~40% with injected ice.

    Only tests that the code runs. Real stellar continua are not power laws, and the real
    field has far too little dust for ice (see the dust stage).
    """
    rng = np.random.default_rng(7)
    d = cfg.cache / "demo_spherex"
    d.mkdir(exist_ok=True)
    wave = np.linspace(0.75, 5.0, 102)
    for k, sid in enumerate(targets["source_id"].values[:cfg.demo_max_spectra]):
        flux = 10 * (wave / 2.0) ** -2.0
        if k % 5 in (0, 1):                            # ~40% get injected ice
            tau = (0.30 * np.exp(-0.5 * ((wave - 3.05) / 0.22) ** 2)
                   + 0.25 * np.exp(-0.5 * ((wave - 4.27) / 0.05) ** 2)
                   + 0.12 * np.exp(-0.5 * ((wave - 4.67) / 0.03) ** 2))
            flux = flux * np.exp(-tau)
        err = 0.01 * flux
        pd.DataFrame({"wavelength_um": wave, "flux": flux + rng.normal(0, 1, wave.size) * err,
                      "flux_err": err}).to_csv(d / f"{sid}.csv", index=False)
    return str(d)


def band_usable(teff, band: str) -> bool:
    """False if the star is cool enough for its own photospheric bands to imitate this ice."""
    if teff is None or not np.isfinite(teff):
        return True                                    # unknown Teff: measure, but see star_teff
    return teff >= TEFF_MIN_FOR_BAND[band]


def stage_ice(cfg: Config, attempt: int, results: dict, gaia, dust=None):
    if gaia is None or not len(gaia.get("targets", [])):
        log.warning("No Gaia ice targets available: ice stage skipped.")
        return None
    targets = gaia["targets"]
    if dust is not None and not dust["feasible"]:
        log.warning("Dust stage: ice is NOT expected in this field. Any SPHEREx measurements below "
                    "should be read as upper limits; a few >3 sigma 'detections' are expected by chance.")
    sdir = cfg.spherex_dir or (make_demo_spherex(cfg, targets) if cfg.demo else None)
    if not sdir or not Path(sdir).exists():
        log.warning("No SPHEREx spectra folder (--spherex-dir). Build one CSV per star listed in "
                    f"{cfg.tables / 'ice_targets.csv'} (wavelength_um, flux, flux_err) from IRSA "
                    "SPHEREx products, named <source_id>.csv. Stage skipped.")
        return None
    rows, spectra = [], {}
    # NOTE: never use DataFrame.iterrows() here: it upcasts the row to float64 and silently
    # rounds 19-digit Gaia source_ids, so file names would no longer match.
    for r in targets.to_dict("records"):
        p = Path(sdir) / f"{int(r['source_id'])}.csv"
        if not p.exists():
            continue
        try:
            w, f, e = with_retries(lambda p=p: read_spectrum(p), cfg, f"read {p.name}")
        except Exception as exc:                       # noqa: BLE001
            note(f"could not read {p.name}: {exc}")
            continue
        teff = r.get("teff_gspphot", np.nan)
        row = dict(source_id=int(r["source_id"]), ra=r["ra"], dec=r["dec"], v_lsr=r.get("v_lsr", np.nan),
                   dist_pc=r["dist_pc"], distance_gspphot=r.get("distance_gspphot", np.nan),
                   A0=r.get("azero_gspphot", np.nan), teff=teff)
        for bname, band in ICE_BANDS.items():
            m = measure_band(w, f, e, band)
            usable = band_usable(teff, bname)
            row.update({f"tau_{bname}": m["tau"], f"err_{bname}": m["tau_err"],
                        f"sig_{bname}": m["sig"], f"usable_{bname}": usable,
                        f"det_{bname}": bool(m["ok"] and usable and m["sig"] > 3),
                        f"ul3_{bname}": 3 * m["tau_err"] if m["ok"] else np.nan})
        rows.append(row)
        spectra[row["source_id"]] = (w, f, e)
    if not rows:
        log.warning("No spectra matched the target list: stage skipped.")
        return None
    ice = pd.DataFrame(rows)
    ice.to_csv(cfg.tables / "ice_results.csv", index=False)
    summ = {}
    for b in ICE_BANDS:
        use = ice[f"usable_{b}"] & ice[f"tau_{b}"].notna()
        d = ice[f"det_{b}"]
        summ[b] = dict(n=len(ice), n_usable=int(use.sum()),
                       n_flagged_cool_star=int((~ice[f"usable_{b}"]).sum()),
                       n_detected_3sigma=int(d.sum()),
                       frac=float(d.sum() / use.sum()) if use.any() else np.nan,
                       expected_false_3sigma=float(use.sum() * norm.sf(3)),
                       median_tau_detected=float(ice.loc[d, f"tau_{b}"].median()) if d.any() else np.nan,
                       median_3sigma_upper_limit=float(ice.loc[use, f"ul3_{b}"].median()) if use.any()
                       else np.nan)
    log.info("\nIce absorption statistics (detection = tau/error > 3, cool stars excluded per band;\n"
             "expected_false_3sigma = chance detections if there were no ice at all):\n"
             + pd.DataFrame(summ).T.round(4).to_string())
    plot_ice(ice, spectra, cfg)
    results["stats"]["ice"] = summ
    return dict(ice=ice)


@safe_plot
def plot_ice(ice, spectra, cfg):
    ids = list(ice.sort_values("sig_H2O", ascending=False)["source_id"].head(6))
    fig, axes = plt.subplots(2, 3, figsize=(14, 6), squeeze=False)
    for ax, sid in zip(axes.ravel(), ids):
        w, f, e = spectra[sid]
        ax.plot(w, f, "k", lw=0.8)
        for b, band in ICE_BANDS.items():
            ax.axvspan(*band["core"], alpha=0.2, label=b)
        ax.set_title(f"Gaia {sid}", fontsize=8)
        ax.set_xlabel("wavelength (um)")
        ax.set_ylabel("flux")
    axes[0, 0].legend(fontsize=7)
    save_fig(fig, cfg.figs / "ice_example_spectra.png")

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    s = 60 if len(ice) < 200 else 12
    for ax, b in zip(axes, ICE_BANDS):
        use = ice[f"usable_{b}"]
        sc = ax.scatter(ice.loc[use, "ra"], ice.loc[use, "dec"], c=ice.loc[use, f"tau_{b}"], s=s,
                        cmap="magma", edgecolor="k", lw=0.3)
        ax.scatter(ice.loc[~use, "ra"], ice.loc[~use, "dec"], s=s, marker="x", c="0.6",
                   label="cool star (band unusable)")
        ax.scatter(ice.loc[ice[f"det_{b}"], "ra"], ice.loc[ice[f"det_{b}"], "dec"], s=3 * s,
                   facecolor="none", edgecolor="c", label=">3 sigma")
        for fc in FIELDS.values():
            ax.plot(fc.ra.deg, fc.dec.deg, "*", ms=14, color="gold", mec="k")
        ax.invert_xaxis()
        fig.colorbar(sc, ax=ax, label=f"tau {b}")
        ax.set_title(f"{b} ice optical depth")
        ax.set_xlabel("RA (deg)")
        ax.set_ylabel("Dec (deg)")
        ax.legend(fontsize=7)
    save_fig(fig, cfg.figs / "ice_maps.png")

    # Water ice vs extinction: real ice follows tau ~ 0.072 (A_V - 3.2); none below threshold.
    use = ice["usable_H2O"] & ice["A0"].notna() & ice["tau_H2O"].notna()
    if use.any():
        fig, ax = plt.subplots(figsize=(7, 4.5))
        ax.errorbar(ice.loc[use, "A0"], ice.loc[use, "tau_H2O"], yerr=ice.loc[use, "err_H2O"],
                    fmt="o", ms=3, color="0.4", elinewidth=0.5, label="SPHEREx targets")
        dd = ice[use & ice["det_H2O"]]
        ax.plot(dd["A0"], dd["tau_H2O"], "o", ms=5, mfc="none", mec="c", label=">3 sigma")
        x = np.linspace(0, max(4.0, float(ice.loc[use, "A0"].max()) * 1.1), 100)
        thr = ICE_AV_THRESHOLD["H2O"]
        ax.plot(x, TAU_H2O_PER_AV * np.clip(x - thr, 0, None), "C0--",
                label=f"Taurus: tau = {TAU_H2O_PER_AV} (A_V - {thr})")
        ax.axhline(0, color="k", lw=0.5)
        ax.set_xlabel("Gaia A0 (mag)")
        ax.set_ylabel("tau(H2O, 3 um)")
        ax.set_title("Water-ice optical depth vs extinction")
        ax.legend(fontsize=7)
        save_fig(fig, cfg.figs / "ice_tau_vs_extinction.png")


# --------------------------------------------------------------------------------------
# Report + main
# --------------------------------------------------------------------------------------
def write_report(cfg: Config, results: dict) -> None:
    results["self_corrections"] = EVENTS
    (cfg.outdir / "summary.json").write_text(
        json.dumps(results, indent=2, default=lambda o: o.item() if isinstance(o, np.generic) else str(o)))
    lines = ["WOW! SIGNAL GAS-MAPPING PIPELINE REPORT", "=" * 42, "",
             f"Gaia data: {RELEASES[cfg.release]['label']}",
             f"Target velocity: {cfg.v_target} km/s (LSR); demo mode: {cfg.demo}", "", "Stage status:"]
    lines += [f"  {k}: {v['status']}" for k, v in results["stages"].items()]
    dust = results["stats"].get("dust")
    if dust:
        lines += ["", "Ice feasibility (dust):", f"  {dust['verdict']}"]
    lines += ["", "Self-corrections applied:"] + ([f"  - {e}" for e in EVENTS] or ["  none"])
    lines += ["", "Outputs:", f"  figures: {cfg.figs}", f"  tables:  {cfg.tables}", f"  log:     {cfg.outdir / 'pipeline.log'}"]
    (cfg.outdir / "report.txt").write_text("\n".join(lines))
    log.info("\n" + "\n".join(lines))


def parse(argv=None) -> Config:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--outdir", default=DEFAULT_OUTDIR, help=f"output folder (default: {DEFAULT_OUTDIR})")
    p.add_argument("--release", choices=list(RELEASES), default="dr3",
                   help="Gaia data release: dr3 (default, stable), dr4 (new), auto (dr4 then dr3)")
    p.add_argument("--interactive", action="store_true", help="ask for the settings (form or prompts)")
    p.add_argument("--demo", action="store_true", help="synthetic data, no network")
    p.add_argument("--radii", nargs="+", type=float, default=[1.0, 2.0])
    p.add_argument("--vtarget", type=float, default=-74.0)
    p.add_argument("--vtol", type=float, default=15.0,
                   help="fixed window half-width (window mode) and HI-map window, km/s")
    p.add_argument("--vtarget-err", type=float, default=2.0, help="1-sigma error of the Wow! LSR velocity")
    p.add_argument("--match", choices=("overlap", "window"), default="overlap",
                   help="overlap: star and Wow! 1-sigma velocity intervals overlap (default); "
                        "window: fixed +/- vtol")
    p.add_argument("--vsys", nargs="+", type=float, default=[0.0, 2.0, 5.0],
                   help="systematic widening levels in km/s for overlap mode (first one = main result)")
    p.add_argument("--hi-cube")
    p.add_argument("--spherex-dir")
    p.add_argument("--refresh", action="store_true", help="ignore cached Gaia results")
    p.add_argument("--login", action="store_true", help="prompt for Gaia credentials")
    p.add_argument("--max-retries", type=int, default=4)
    p.add_argument("--no-dust-map", action="store_true",
                   help="skip the SFD dust-map query (IRSA) in the dust stage; use Gaia A0 only")
    # parse_known_args ignores foreign arguments, e.g. the "--f=kernel.json" that Jupyter/VS Code
    # notebooks put in sys.argv. In a notebook with no argv given, behave as if no flags were passed.
    if argv is None and "ipykernel" in sys.modules:
        argv = []
    a, _unknown = p.parse_known_args(argv)
    return Config(outdir=Path(os.path.expanduser(a.outdir)), demo=a.demo, radii_deg=tuple(a.radii),
                  v_target=a.vtarget, v_tol=a.vtol, v_target_err=a.vtarget_err, match=a.match,
                  v_sys=tuple(a.vsys), hi_cube=a.hi_cube, spherex_dir=a.spherex_dir,
                  refresh=a.refresh, login=a.login, max_retries=a.max_retries,
                  release=a.release, gaia_tables=RELEASES[a.release]["tables"],
                  dust_map=not a.no_dust_map,
                  base_delay=0.1 if a.demo else 20.0)


def main(argv=None):
    EVENTS.clear()
    cfg = parse(argv)
    setup_logging(cfg)
    results = {"stages": {}, "stats": {}}
    gaia = run_stage("1. Gaia: query + velocity analysis", lambda a: stage_gaia(cfg, a, results), cfg, results)
    run_stage("2. HI gas map", lambda a: stage_hi(cfg, a, results, gaia), cfg, results)
    dust = run_stage("3. Dust: ice feasibility", lambda a: stage_dust(cfg, a, results, gaia), cfg, results)
    run_stage("4. SPHEREx ice absorption", lambda a: stage_ice(cfg, a, results, gaia, dust), cfg, results)
    write_report(cfg, results)
    return results


# --------------------------------------------------------------------------------------
# Easy front-end: a form in a notebook, or simple prompts in a terminal
# --------------------------------------------------------------------------------------
def values_to_argv(v: dict) -> list[str]:
    """Turn the form/prompt answers into the command-line style list that main() understands."""
    radii = [x for x in str(v["radii"]).replace(",", " ").split() if x]
    argv = ["--outdir", str(v["outdir"]), "--release", v["release"],
            "--radii", *radii, "--vtarget", str(v["vtarget"]), "--vtol", str(v["vtol"])]
    if str(v.get("hi_cube", "")).strip():
        argv += ["--hi-cube", str(v["hi_cube"]).strip()]
    if str(v.get("spherex_dir", "")).strip():
        argv += ["--spherex-dir", str(v["spherex_dir"]).strip()]
    for flag, key in (("--login", "login"), ("--refresh", "refresh"), ("--demo", "demo")):
        if v.get(key):
            argv.append(flag)
    return argv


def _run_with_values(v: dict):
    argv = values_to_argv(v)
    print("Running with:", " ".join(argv), "\n")
    try:
        return main(argv)
    except Exception as exc:                           # noqa: BLE001
        print(f"Pipeline stopped: {brief(exc, 300)}")


def _launch_widgets():
    import ipywidgets as W
    from IPython.display import display
    st = {"description_width": "150px"}
    lay = W.Layout(width="760px")
    f = dict(
        release=W.Dropdown(options=[(r["label"], k) for k, r in RELEASES.items()], value="dr3",
                           description="Gaia data release:", style=st, layout=lay),
        radii=W.Text(value="1, 2", description="Radii (degrees):", style=st, layout=lay),
        vtarget=W.FloatText(value=-74.0, description="Wow! velocity (km/s):", style=st),
        vtol=W.FloatText(value=15.0, description="+/- tolerance (km/s):", style=st),
        outdir=W.Text(value=DEFAULT_OUTDIR, description="Output folder:", style=st, layout=lay),
        hi_cube=W.Text(value="", placeholder="optional: path to an HI cube .fits",
                       description="HI cube file:", style=st, layout=lay),
        spherex_dir=W.Text(value="", placeholder="optional: folder of <source_id>.csv spectra",
                           description="SPHEREx folder:", style=st, layout=lay),
        login=W.Checkbox(value=False, description="Log in to Gaia (asks username and password)", indent=False),
        refresh=W.Checkbox(value=False, description="Re-download (ignore saved results)", indent=False),
        demo=W.Checkbox(value=False, description="Demo mode (fake data, no network)", indent=False),
    )
    run = W.Button(description="Run pipeline", button_style="success", icon="play")
    out = W.Output()

    def on_click(_):
        run.disabled = True
        out.clear_output()
        try:
            with out:
                _run_with_values({k: w.value for k, w in f.items()})
        finally:
            run.disabled = False

    run.on_click(on_click)
    display(W.VBox([W.HTML("<b>Wow! Signal gas-mapping pipeline</b>"), *f.values(), run, out]))
    return f, run


def _launch_prompts():
    def ask(q, default):
        a = input(f"{q} [{default}]: ").strip()
        return a if a else default
    print("Gaia data release options:")
    for k, r in RELEASES.items():
        print(f"  {k:5s} {r['label']}")
    v = dict(release=ask("Release (dr3/dr4/auto)", "dr3"), radii=ask("Radii in degrees", "1 2"),
             vtarget=ask("Wow! velocity km/s (LSR)", "-74"), vtol=ask("+/- tolerance km/s", "15"),
             outdir=ask("Output folder", DEFAULT_OUTDIR),
             hi_cube=ask("HI cube file (blank to skip)", ""),
             spherex_dir=ask("SPHEREx spectra folder (blank to skip)", ""))
    for key, q in (("login", "Log in to Gaia?"), ("refresh", "Ignore saved results?"), ("demo", "Demo mode?")):
        v[key] = ask(f"{q} (y/n)", "n").lower().startswith("y")
    if v["release"] not in RELEASES:
        print(f"Unknown release '{v['release']}', using dr3")
        v["release"] = "dr3"
    return _run_with_values(v)


def launch():
    """Easy start: shows a form in a Jupyter/VS Code notebook, or asks questions in a terminal."""
    if "ipykernel" in sys.modules:
        try:
            return _launch_widgets()
        except ImportError:
            print("Tip: pip install ipywidgets for a point-and-click form. Using prompts instead.\n")
    return _launch_prompts()


if __name__ == "__main__":
    if "--interactive" in sys.argv:
        launch()
    else:
        main()