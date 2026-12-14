# Project context

This repository studies colocalization across simulated human and cattle genetic architectures.

## Terminology

- **Publication simulation:** a run listed in `simulation_data/farm_sims_for_publication/RUNS.tsv`.
- **Arm:** a causal-locus sampling strategy shared across the six simulation categories.
- **Category:** one demographic and selection scenario, identified by its letter in the publication manifest.
- **Replicate:** one independently seeded run within an arm and category.
- **B-style panel:** minor allele frequency by selection coefficient for all simulated GWAS variants.
- **C-style panel:** fastEnloc outcome by minor allele frequency for the 25 GWAS causal loci in each run.

## O2 access

Use the persistent O2 bridge for monitoring and supported operations. For shell commands and transfers, use `o2-ssh` and `o2-rsync` through their shared connections; avoid bare SSH so routine checks do not prompt repeated Duo approvals.
