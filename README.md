# APOE ε4 dose after amyloid positivity in mild cognitive impairment

This project estimates the association between APOE ε4 dose and progression after amyloid positivity. ADNI provides the primary analysis. OASIS-3 provides an independent analysis of progression to a Clinical Dementia Rating of 1 or higher.

## Project layout

```text
notebooks/           Numbered Jupyter source notebooks
  executed/          Local notebook copies with outputs
scripts/             Notebook runner and analysis helpers
code/                Legacy dataset audit
requirements.txt     Pinned Python dependencies
Clinical/            Authorized source tables and cohort master files
analysis_data/       Generated participant-level cohorts and model objects
results/csv/         Generated tables and diagnostics
results/plots/       Generated figures
reports/             Local study specifications, evidence, and QC reports
manuscript/          Local manuscript drafts and tables
```

Git includes the code, Python requirements, this README, and the ignore rules. Keep the local data, executed notebooks, and generated files in the paths shown above. Open copies in `notebooks/executed/` to inspect outputs in Jupyter. To rerun cells interactively, set the kernel's working directory to the repository root first.

## Set up the environment

From the repository root on Linux, use Python 3.12 and R 4.5.3.

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m ipykernel install --sys-prefix \
  --name apoe-mci-phase1 --display-name 'APOE MCI (project .venv)'
```

Install the R packages into a project-local library. Keep `R_LIBS_USER` set in the shell that runs the notebooks. Installing packages from source may require the system C, C++, and Fortran toolchains.

```bash
export R_LIBS_USER="$PWD/.r-library"
mkdir -p "$R_LIBS_USER"
Rscript --vanilla -e '
  repo <- "https://cloud.r-project.org"
  install.packages("remotes", repos = repo)
  versions <- c(renv = "1.3.1", survival = "3.8-12", icenReg = "2.0.16",
                rstpm2 = "1.7.1", coxphf = "1.13.4", cmprsk = "2.2-12",
                jsonlite = "2.0.0")
  for (pkg in names(versions)) {
    remotes::install_version(pkg, version = versions[[pkg]],
                             repos = repo, upgrade = "never")
  }
'
.venv/bin/python scripts/execute_notebooks.py notebooks/00_*.ipynb
```

In the original study workspace, the notebooks use `.r-runtime/bin/Rscript` and activate the local `renv` environment when its lockfile is present. The command above uses `Rscript` on `PATH` in a fresh checkout.

## Obtain and place the data

Request access from the data providers. Keep the original release filenames and folder names. Later releases can differ in coverage and coding, and the notebooks check against the frozen study inputs. [ADNI data access](https://adni.loni.usc.edu/data-samples/adni-data/), [OASIS data access](https://sites.wustl.edu/oasisbrains/request-access/)

| Local path | Contents |
| --- | --- |
| `Clinical/adni/Tables/` | ADNI exports for DXSUM, APOERES, Roche Elecsys CSF, Study Entry, and PTDEMOG. The ADNI censoring and robustness analyses also read TREATDIS, STUDYSUM, RECADV, ADVERSE, MMSE, CDR, and UCSFFSX7. The historical audits also use ADAS and DATADIC. |
| `Clinical/adni/adni_clinical_master.csv` | The frozen project ADNI master with `subject_id`, `visit_id`, and `upennbiomk_roche_elecsys__ABETA42`. The cohort notebook checks the raw CSF linkage against it. |
| `Clinical/oasis/OASIS3/OASIS3_data_files/scans/` | The original OASIS-3 export tree. Preserve each form's `resources/csv/files/` folders. The analysis reads `OASIS3_demographics.csv`, `OASIS3_UDSb4_cdr.csv`, and `OASIS3_amyloid_centiloid.csv`, plus additional clinical forms in the historical audits. |
| `Clinical/oasis/OASIS3/oasis3_clinical_master.csv` | The frozen project OASIS-3 master with `subject_id`, `visit_id`, and `amyloid_centiloid__Centiloid_fSUVR_rsf_TOT_CORTMEAN`. The cohort notebook checks the raw PET linkage against it. |

The independent reconstruction and rendering in notebooks 28 and 30 open exact paths. In `Clinical/adni/Tables/`, use the archived `All_Subjects_DXSUM_26Aug2025.csv`, `All_Subjects_APOERES_26Aug2025.csv`, `All_Subjects_UPENNBIOMK_ROCHE_ELECSYS_29Sep2025.csv`, `All_Subjects_Study_Entry_21Aug2025.csv`, `PTDEMOG_06Oct2026.csv`, `All_Subjects_CDR_26Aug2025.csv`, and `All_Subjects_MMSE_21Aug2025.csv`. Under the OASIS-3 `scans/` folder, the forms are `demo-demographics/`, `UDSb4-Form_B4__Global_Staging__CDR__Standard_and_Supplemental/`, and `Centiloid-Amyloid_Centiloid_Values/`.

Obtain the two frozen master CSVs and the full frozen source inventory from the study team through an authorized channel. The cohort notebooks use the master files for linkage checks. The exact-study audits also verify the complete `Clinical/` inventory, including ancillary files from the original workspace. Historical audits use `Clinical/aibl/` and `Clinical/oasis/OASIS2/` for inventory checks.

Place the frozen study specification, its checksum file, and the preregistration draft at `reports/final_analysis_specification.md`, `reports/specification_freeze.sha256`, and `reports/preregistration_phase2_draft.md`. Place the study team's clinical checksum manifest at `.venv/clinical_source_fingerprints.json`. These items accompany the frozen project data.

## Run the analysis

After placing the inputs, execute notebooks 05–25 in order from the repository root. The runner writes a separate executed copy and leaves the source notebook ready for Git.

```bash
.venv/bin/python scripts/execute_notebooks.py notebooks/{0[5-9],1[0-9],2[0-5]}_*.ipynb
```

- **05–08** build and verify the ADNI and OASIS-3 cohorts and save protected risk sets.
- **09–14** run the ADNI preflight, primary survival models, and verification.
- **15–23** run ADNI sensitivity analyses and the OASIS-3 consistency analysis.
- **24–25** generate the study tables and figures.

Notebooks **01–04** replay the original design and release audits. They also require archived local reports and assay documents under `reports/sources/`, the historical project notes, and the audit manifest under `.venv/elecsys_validation_history.json`. Notebooks **26–32** verify the frozen results and generate or audit reviewed tables and figures. Those stages require the corresponding archived inputs under `reports/` and `manuscript/`. Use each notebook's input list to identify the files for that stage.

## Check source files before sharing

New source files stay local until their exact paths are added to `.gitignore`. Name source notebooks with a two-digit sequence and lowercase words separated by underscores, as in `05_adni_final_cohort_construction.ipynb`. Keep outputs in `notebooks/executed/`.

If Jupyter saved outputs in a source notebook, clear them before staging the file. The exporter takes notebook filenames.

```bash
.venv/bin/python scripts/export_notebook_sources.py 05_adni_final_cohort_construction.ipynb
python3 scripts/check_release.py --index
python3 scripts/check_release.py --ref HEAD
```

The index check reads the staged files. The ref check also inspects earlier commits reachable from the checked-out commit.
