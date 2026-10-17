# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [v0.1.0] - 2026-10-17

### Added

- Initial scaffold of the RIBOLD Ribo-seq pipeline: Python wrapper (`ribold`),
  Snakemake workflow skeleton (`workflow/Snakefile`, `workflow/rules/*.smk`,
  `workflow/scripts/`), config template (`config/config.yaml`), Rivanna SLURM
  cluster profile (`config/rivanna/`), pre-commit hooks, docs scaffold, and
  test stubs.
