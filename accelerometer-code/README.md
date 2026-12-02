# Global mean temperature smoothing and acceleration

This folder contains R and Python implementations for smoothing adjusted global mean surface temperature (GMST) series with B-splines and estimating their first and second time derivatives. The scripts use the supplied monthly CSV and produce plots and endpoint estimates.

## Contents

- `GMST_adjusted_clean.csv` — monthly temperature-series data. Columns include time, NASA, NOAA, HadCRU, Berkeley (`Berk`) and ERA5 values, with adjusted series where supplied. The analysis scripts currently use the adjusted NASA, NOAA, HadCRU and Berkeley series.
- `smooth-accelerometer-grl.py` — Python implementation.
- `smooth-accelerometer-grl.R` — R implementation.
- `CITATION.cff` — citation metadata.
- `.zenodo.json` — metadata for Zenodo's GitHub integration.

## Python

Run from this directory. Dependencies are listed in `requirements.txt`.

```bash
python -m pip install -r requirements.txt
python smooth-accelerometer-grl.py
```

The script writes `GMST_FDA_acceleration.png` to the current directory.

## R

The R script uses the `fda` and `sandwich` packages. **The checked-in R script currently has unresolved references (`Lfd_pen` and `t_grid`) and should be corrected and tested before relying on it.** The Python script is the runnable implementation as currently provided.

## Data provenance and licensing

The CSV is included as supplied in this repository. Its upstream source, version/date, and any separate terms for redistribution are not documented here; confirm and add those details before depositing or redistributing the data through Zenodo. The repository has a GPL-3.0 license, but that alone does not establish the licensing or provenance of third-party data in the CSV. The code also refers to Foster and Ramstorf (2026) without a complete bibliographic reference; add the verified article citation and dataset source before publication.

## Zenodo

Zenodo's GitHub integration creates a record from a **GitHub repository release**, not from a subdirectory by itself. If the integration is enabled for this repository, creating a GitHub release will archive the repository; it will not make a folder-only deposit. For a folder-only record, create an archive containing this directory and upload it as a new Zenodo software deposit, then review the metadata and data rights before publishing. Do not publish until the provenance and rights notes above have been resolved.

A DOI is assigned by Zenodo when the deposit is published. Add that DOI to `CITATION.cff` and this README after publication.
