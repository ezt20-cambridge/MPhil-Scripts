# AM fungal eggNOG-mapper Slurm array package

This folder is prepared to run eggNOG-mapper separately on seven AM fungal
proteomes using one Slurm job array.

## Before submission

1. Put these protein FASTA files in the `proteomes/` folder:

- Ambispora_leptoticha_protein.faa
- Diversispora_epigaea_protein.faa
- Entrophospora_SA101_protein.faa
- Funneliformis_mosseae_protein.faa
- Gigaspora_margarita_protein.faa
- Paraglomus_brasilianum_protein.faa
- Rhizophagus_irregularis_protein.faa

2. Edit `run_eggnog_array.sh`.

Your labmate must set:

- the correct Slurm account, if required;
- the correct Sapphire Rapids partition name, if required;
- the eggNOG database directory;
- the module or Conda environment used to load eggNOG-mapper.

3. Compare the `emapper.py` command with the already working Diversispora
command. Use the exact tested options if they differ.

## Submit

From inside this folder:

```bash
mkdir -p logs results
sbatch run_eggnog_array.sh
```

Check status:

```bash
squeue -u "$USER"
```

## Output

Each species will receive its own directory under `results/`.

The principal annotation file will normally be:

```text
results/SPECIES/SPECIES.emapper.annotations
```

## Notes

- Rice is intentionally excluded.
- The job requests 32 CPUs, 128 GB RAM, and 24 hours per species.
  Your labmate can adjust these values to match the HPC allocation.
- If only some species should be run, change the `#SBATCH --array=1-7` line.
  For example, `#SBATCH --array=2` runs only Diversispora.
