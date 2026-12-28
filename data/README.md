# PMM-RTE Data Manifest

Prepared: 2026-06-29 REVSTAT submission; updated 2026-12-28 for the first revision.

This directory contains local copies of the public datasets used by the PMM-RTE
study. The purpose is to remove hidden
`utils::data()` dependencies on locally installed R packages and keep all
data-related files inside the reproducibility track.

## raw

| file | source | role in PMM-RTE work | response/model |
|---|---|---|---|
| `ISLR2_College.csv` | `ISLR2::College` | real-data repeated-split pilot | `Expend ~ Apps + Accept + Enroll + Top10perc + Top25perc + F.Undergrad + P.Undergrad + Outstate + Room.Board + Books + Personal + PhD + Terminal + S.F.Ratio + perc.alumni + Grad.Rate` |
| `nlme_Remifentanil.csv` | `nlme::Remifentanil` | real-data repeated-split pilot | `conc ~ Time + Rate + Amt + Age + Wt + Ht + LBM + BSA` |
| `sandwich_InstInnovation.csv` | `sandwich::InstInnovation` | real-data repeated-split pilot | `value ~ cites + patents + precites + randd + sales + employment + capital + competition + competition4 + acompetition + tobinq + institutions + dedicated + transient + quasiindexed` |
| `MASS_cement_Hald_Portland.csv` | `MASS::cement` | Portland/Hald illustrative multicollinearity benchmark | `y ~ x1 + x2 + x3 + x4` |

## Notes

- Synthetic Monte Carlo datasets are generated on demand by
  `scripts/01_run_mc_asymmetric.R` and `scripts/02_run_mc_symmetric.R`; they are
  not stored as static raw data.
- `scripts/03_run_realdata.R` reads the real-data pilot datasets from
  `data/raw`.
- Portland/Hald cement (`n = 13`) is kept as a diagnostic only. The manuscript no
  longer uses it.
- The raw datasets are public package datasets; see `data_manifest.md` for
  provenance. Original dataset/package terms remain applicable to those files.
