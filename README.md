# Wow! Signal field: gas and ice pipeline (updated)

This is an updated version of the original project ([Signal_Wow](https://github.com/emilyaleman/Signal_Wow)).
The goal is to test whether SPHEREx can map interstellar ice in the Wow! Signal field,
around RA 19h25m–19h28m, Dec −26°57′ (Galactic l ≈ 12°, b ≈ −19°).

## Result so far: there is too little dust in this field for ice

| Measure | Value | Ice needs |
|---|---|---|
| SFD dust map, A_V through the whole Galaxy (max within the 4° cut-outs) | **≤ 0.29 mag** | H₂O ≳ 3.2, CO₂ ≳ 4.3, CO ≳ 6.7 mag |
| Gaia DR3 GSP-Phot A0, 7,127 stars: median / 99th percentile | **0.38 / 1.83 mag** | same |
| Stars above the H₂O-ice threshold | **0** | |
| Predicted τ(H₂O, 3 µm) with the Taurus relation τ = 0.072 (A_V − 3.2) | **0** | |

This is a diffuse, high-latitude line of sight. SPHEREx spectra of this field should give
**upper limits on ice, not an ice map**. That limit is still a valid result: it constrains
any dense, cold cloud associated with the Wow! position. See `wow_output/figures/dust_extinction.png`.

Gaia's A0 sits slightly above the dust map's total, which caps what any star can have.
GSP-Phot is known to overestimate extinction at low reddening, so trust the dust map more here.

## SPHEREx spectra of the Wow! beam stars (`spherex_spectra/`)

`spherex_extract.py` builds one spectrum per star from SPHEREx Level 2 spectral images
(IRSA, DR1 + QR3). It has been run for the **93 Gaia stars inside the two Big Ear beams**
(8′ × 40′ around each Wow! position, G = 9.7–15.0).

- **One CSV per star:** `spherex_spectra/<gaia_source_id>.csv`. Each row is one SPHEREx image,
  with `wavelength_um, flux, flux_err` (flux in µJy), `bandwidth_um` and `use` (0 = rejected),
  plus diagnostics (detector, obs_id, release, mjd, pixel position, chi2_red, neighbours fitted).
  `spherex_spectra/_index.csv` summarises all stars.
- **Coverage:** 801 images, typically ~300 usable points per star from 0.75 to 5.0 µm,
  with a median S/N of ~50 per point.

**How it works.** For each star and each image, only an 11×11-pixel stamp is read from IRSA,
using HTTP byte ranges (up to 100 per request), from the IMAGE, FLAGS and VARIANCE layers.
FLAGS is RICE-compressed, so each row is decompressed. The per-detector ePSF tables are
downloaded once. The star is moved to the image epoch with its Gaia proper motion. The
official ePSF of the nearest PSF zone is then fitted, together with any Gaia neighbours
(G < 19, up to 4 mag fainter than the target) and a constant background, weighted by the
variance, with bad pixels masked. Flux = amplitude × pixel solid angle. Points whose core
pixels are flagged (mostly saturation) or whose fit failed are marked `use=0`.

This is ~1000× less data than downloading the full images, which matters at a slow
connection: the 93 stars took ~27 minutes. The DR1 all-sky cube was not used because IRSA
states it is for visualisation only.

**Checks**
- Pixel values and flags read this way are identical to IRSA's own cutouts of the same image.
- Fitting with a free centre gives PSF centring offsets of ≤ 0.05 px.
- Repeat epochs agree to ~1–2%.
- **Flux calibration against 2MASS:** SPHEREx/2MASS = 0.993 at J (1.235 µm, 76 stars) and
  1.004 at Ks (2.16 µm, 77 stars), with 2–3% scatter.

**Ice result (pipeline stage 4, `wow_output/tables/ice_results.csv`).** No star shows ice
absorption above 3σ in any band (0 of 83 / 91 / 87 usable stars for H₂O / CO₂ / CO).
Median per-star 3σ noise limits: τ(H₂O) < 0.023, τ(CO₂) < 0.042, τ(CO) < 0.066.

**Caveat: stellar photospheres set the real floor.** The τ values are offset from zero
(median τ(H₂O) = −0.024, τ(CO₂) = −0.050), because real stellar continua are not power laws.
The star's own CO band (≥ 4.29 µm) falls in the CO₂ ice window. Treating that offset as the
ice-free zero point, which is reasonable here given A_V ≈ 0.3, no star exceeds it by more than
3× the star-to-star scatter in H₂O (τ < ~0.05). In CO₂ and CO a few stars exceed it by up to
~0.14, which is most likely stellar features, not ice. Translated with the Taurus relation,
τ(H₂O) < 0.05 means there is no cloud with A_V ≳ 4 mag in front of any of these stars.
This is consistent with the dust map.

To extract more stars: `python spherex_extract.py --select radius --radius-arcmin 30`, or
`--select all` for all 9,675 targets (many hours). Runs are resumable.

## What changed compared with the original

1. **Ice targets are all good Gaia stars, not velocity-matched ones.** Ice absorbs light from
   material in front of a star, so the star's own radial velocity is irrelevant. SPHEREx
   (R ≈ 40–130) cannot measure a gas velocity either. The −74 km/s selection is kept for
   the Gaia and HI comparisons only. The target list (9,675 stars) is written to
   `wow_output/tables/ice_targets.csv`.
2. **New stage 3, "Dust: ice feasibility".** Uses per-star Gaia GSP-Phot extinction plus the
   SFD dust map (IRSA) to decide whether ice is possible before any SPHEREx work.
   Outputs: `tables/extinction_vs_distance.csv`, `tables/sfd_dust_map.csv`,
   `figures/dust_extinction.png`, and a verdict in `report.txt`.
3. **Gaia now supplies what the ice measurement needs**: A0, A_G, Teff and distance
   (`azero_gspphot`, `ag_gspphot`, `teff_gspphot`, `distance_gspphot`).
4. **Cool-star flags.** Stars with Teff < 4500 K are excluded from the CO band, and stars with
   Teff < 3800 K from the H₂O band. In those stars the star's own CO and water bands imitate ice.
5. **More honest ice errors.** The error of each τ now includes the uncertainty of the
   continuum fit, inflated when the continuum isn't a clean power law. In a test on
   ice-free synthetic spectra, τ/error now has a standard deviation of about 1.0 (was 1.2).
   False 3σ detections drop by about 10×; on a curved continuum the H₂O false rate falls
   from 8.4% to 2.1%. The stage also reports 3σ upper limits per star and the number of
   chance detections expected.
6. **New plot**: τ(H₂O) vs A0 against the Taurus relation (`figures/ice_tau_vs_extinction.png`,
   produced once there are SPHEREx spectra).
7. **Bug fix: RUWE cut.** DR3 keeps `ruwe` in `gaia_source`. The old code joined a
   non-existent `gaiadr3.ruwe` table, got HTTP 500, and silently skipped the cut.
   With the cut, the good-quality sample goes from 12,519 to 11,382 stars, and the
   −74 km/s candidates from 612 to 548.
8. **Portable output folder**: `wow_output/` next to the script instead of a fixed path.
   Use `--no-dust-map` to skip the IRSA query.

## Still not done (needed before real ice measurements)

- **SPHEREx spectra for the other ~9,580 stars.** Only the 93 beam stars have been
  extracted so far (see above).
- **Stellar-template continuum.** The baseline under each band is still a smooth power law.
  On the real spectra this leaves systematic offsets of a few hundredths in τ (see the caveat
  above), and stellar CO contaminates the CO₂ and CO windows. Fitting stellar model spectra
  (or empirical templates by Teff) would remove this.
- **HI cube.** Stage 2 needs an HI4PI or GALFA-HI cube (`--hi-cube`) to compare with the
  −74 km/s gas.
- The ice thresholds and τ–A_V relation are Taurus values; other clouds differ by 1–2 mag.
- `Gaia_Data-1.ipynb` is unchanged and still contains a pasted copy of the *old* pipeline
  in one cell. Import `wow_gas_pipeline` instead of running that cell.

## Run

```bash
python wow_gas_pipeline.py                     # Gaia DR3 + dust map; outputs in wow_output/
python wow_gas_pipeline.py --demo --outdir demo_out   # synthetic data, no network
python spherex_extract.py                      # SPHEREx spectra for the beam stars
python wow_gas_pipeline.py --spherex-dir spherex_spectra   # ice measurement (stage 4)
python wow_gas_pipeline.py --hi-cube cube.fits --spherex-dir spherex_spectra
```

`wow_output/cache/spherex_extract/` holds the extraction checkpoint (every measurement,
the image list and the Gaia neighbours). Rerunning `spherex_extract.py` then rebuilds the
CSVs without downloading again.

Requires: numpy, pandas, scipy, matplotlib, astropy (>= 6), astroquery, requests.
