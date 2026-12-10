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

- **SPHEREx data retrieval.** The script still expects one `<source_id>.csv`
  (`wavelength_um, flux, flux_err`) per star in `--spherex-dir`. Those spectra have to be
  built from IRSA SPHEREx products, by forced photometry on the spectral images or from a
  released SPHEREx catalog, for the stars in `ice_targets.csv`.
- **Stellar-template continuum.** The baseline under each band is still a smooth power law.
  The cool-star flags avoid the worst cases, but a curved stellar continuum can still
  imitate weak H₂O ice (about 2% false 3σ rate in the test above).
- **HI cube.** Stage 2 needs an HI4PI or GALFA-HI cube (`--hi-cube`) to compare with the
  −74 km/s gas.
- The ice thresholds and τ–A_V relation are Taurus values; other clouds differ by 1–2 mag.
- `Gaia_Data-1.ipynb` is unchanged and still contains a pasted copy of the *old* pipeline
  in one cell. Import `wow_gas_pipeline` instead of running that cell.

## Run

```bash
python wow_gas_pipeline.py                     # Gaia DR3 + dust map; outputs in wow_output/
python wow_gas_pipeline.py --demo --outdir demo_out   # synthetic data, no network
python wow_gas_pipeline.py --hi-cube cube.fits --spherex-dir spherex_spectra/
```

Requires: numpy, pandas, scipy, matplotlib, astropy, astroquery.
