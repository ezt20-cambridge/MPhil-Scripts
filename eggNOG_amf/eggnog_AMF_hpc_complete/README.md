# AM fungal eggNOG-mapper HPC package

This package runs seven AM fungal protein FASTAs as separate Slurm array tasks.

## What it handles

- Checks or installs eggNOG-mapper in a private micromamba environment.
- Prefers an existing shared HPC eggNOG database.
- Optionally attempts a private database download.
- Validates eggNOG, the database, and all seven FASTAs.
- Runs one species per Slurm array task using DIAMOND and fungal scope.
- Limits concurrent jobs, resumes interrupted runs, and skips completed species.
- Produces separate logs/results and a completion summary.

## What your colleague must configure

Edit `config.sh` and determine the HPC-specific values for `SLURM_ACCOUNT`, `SLURM_PARTITION`, `EGGNOG_LOAD_COMMAND`, and `EGGNOG_DATA_DIR`. No portable script can infer these values.

A shared eggNOG database is strongly preferred because the database is large and the upstream downloader has recently had URL/404 problems.

## 1. Add the protein FASTAs

Put the seven `.faa` files named in `proteomes.tsv` inside `proteomes/`. If filenames differ, change column 2 of `proteomes.tsv`.

## 2. Configure and check eggNOG

```bash
nano config.sh
bash setup_eggnog.sh
```

The colleague can look for an HPC installation with:

```bash
module avail eggnog
module spider eggnog
```

They should ask administrators for a shared eggNOG database path.

## 3. Validate

```bash
bash validate_inputs.sh
```

Do not submit until it reports `VALIDATION PASSED`.

## 4. Submit

```bash
bash submit.sh
squeue -u "$USER"
```

## 5. Check results

```bash
bash check_results.sh
grep -H -i -E "error|failed|killed|out of memory" logs/*.err logs/*.out
```

Submitting again is safe: completed species are skipped and incomplete runs use `--resume`.

Main outputs are `results/SPECIES/SPECIES.emapper.annotations`.

Rice is intentionally excluded because curated rice annotation is preferable unless directly comparable eggNOG categories are specifically required.
