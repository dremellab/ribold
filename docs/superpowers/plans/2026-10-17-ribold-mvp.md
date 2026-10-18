# RIBOLD v0.1.0 MVP Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Turn the RIBOLD scaffold into a working Ribo-seq pipeline on
Rivanna. It covers SE and PE trimming, bowtie2 contaminant removal, STAR
genome + transcriptome alignment, a CDS count matrix, riboWaltz P-site QC and
MultiQC.

**Architecture:** This is a Snakemake 9 workflow in the HAROLD/chroma2
style. There is one `.smk` file per stage, and the existing `ribold` Python
wrapper drives it. Logic that can be tested lives in `workflow/scripts/_*.py`
and is covered by pytest. Rules are shell blocks that run inside Apptainer
containers. PE input is reduced to single-end at trimming (fastp `--merge`,
or R1 only), so every rule downstream takes one FASTQ per sample.

**Tech Stack:** Snakemake 9.9 (shared `pipelines` mamba env), Python 3.11,
pandas, PyYAML, pytest. The tools, all containerised, are fastp, FastQC,
bowtie2, STAR 2.7.6a, samtools, featureCounts, riboWaltz 2.0 (R) and
MultiQC.

**Spec:** `docs/superpowers/specs/2026-10-17-ribold-mvp-design.md`. Read it
before starting any task.

## Global Constraints

- Platform: Rivanna SLURM only. Set up the environment with
  `source /project/dremel_lab/scripts/.sh_common && mamba activate pipelines`.
- Do not pin or install Snakemake. Python is 3.11, and the only third-party
  imports allowed are those already in `pipelines` (pandas, PyYAML, pytest).
- Rule style:
  - paths via `join(RESULTSDIR, "{sample}", "<tool>", ...)`
  - `threads: _get_threads("<rule>", profile_config)`
  - `resources: runtime=lambda wildcards, attempt: _get_runtime_with_retries("<rule>", profile_config, attempt)`
  - `container: config["containers"]["<tool>"]`
  - `log: join(_logdir("<rule>"), "{sample}.log")`
  - shell blocks are `r"""` strings that start with `set -exo pipefail`,
    `mkdir -p $(dirname {log})` and `exec > >(tee -a {log}) 2>&1`
  - braces are doubled for literal `{}`
- Memory and runtime go only in `config/rivanna/config.yaml` under
  `set-resources`, never in rules. Threads go under `set-threads` and also
  under `set-resources.<rule>.threads`, because `_get_threads` reads the
  latter.
- STAR's `--outTmpDir` is `join(TEMPDIR, "star_align", "{sample}", str(uuid4()))`.
  Create its parent, check that the parent is writable, `rm -rf` the dir,
  and `trap 'rm -rf ...' EXIT`. Never pre-create the dir itself.
- Containers:
  - Reuse the tags in `config/config.yaml`.
  - Add `star: "docker://nciccbr/ccbr_star_2.7.6a:latest"` and
    `star_ucsc_cufflinks: "docker://nciccbr/charlie_star_ucsc_cufflinks:v0.4.1"`
    (copied from HAROLD).
  - Add `ribowaltz: "docker://quay.io/biocontainers/ribowaltz:2.0--r44hdfd78af_1"`,
    falling back to `2.0--r43hdfd78af_0` if the first does not pull.
  - Remove `mrna_assembly`.
- Commits:
  - Conventional Commits (`feat(trim): ...`), scope = stage.
  - No AI or co-author trailers.
  - Pre-commit hooks must pass; never use `--no-verify`.
- Code, docs and comments may name no institution or cluster other than
  Rivanna, UVA and the Dremel Lab.
- Reference files live in `/project/dremel_lab/workflows/reference_data/fasta_gtf`
  (`REFS_DIR`). Host `hg38` resolves to `REFS_DIR/hg38.fa` and
  `REFS_DIR/hg38.gtf`.

## Review Focus

1. **PE merged-read orientation.** If fastp wrote merged reads in R2
   orientation, every PE sample would count on the wrong strand with
   `-s 1`. Expected: merged reads have R1 orientation and equal the insert.
   Pinned by `tests/test_trim_fastp.py::test_pe_merge_returns_insert_in_r1_orientation`
   (Task 4).
2. **Wrong or unset adapter on SE data.** Reads stay at full length, all are
   dropped by `max_len`, and the run fails in some odd later step. Expected:
   `init.smk` rejects `"auto"` for SE samples. `trim_adapters` fails with a
   message naming the sample when fewer than 10,000 reads survive. Pinned by
   `tests/test_samples.py::test_se_with_auto_adapter_rejected` (Task 1) and
   `tests/test_trim_fastp.py::test_min_reads_guard_fails_with_sample_name`
   (Task 4).
3. **Blank R2 cells in a mixed sheet.** Spreadsheet exports put
   whitespace-only or empty values in `path_to_R2`. Expected: whitespace-only
   is treated as SE, not as a missing file. Pinned by
   `tests/test_samples.py::test_whitespace_r2_is_se` (Task 1).
4. **Contaminant GTF contigs absent from the host FASTA.** This happens when
   swapping in another host or GTF. Expected: the run fails before indexing,
   listing every missing contig. Pinned by
   `tests/test_build_contaminant_fasta.py::test_missing_contigs_listed`
   (Task 2).
5. **A weak sample with almost no CDS reads in riboWaltz.** Expected: that
   sample gets placeholder plots and a frame summary flagged `low_counts`,
   and the run carries on. Pinned by Task 6, Step 4 (synthetic low-count
   BAM).

---

### Task 1: Sample sheet parsing and trim-config validation

**Files:**

- Create: `workflow/scripts/_samples.py`
- Create: `tests/test_samples.py`
- Create: `tests/dryrun.sh`
- Modify: `workflow/rules/init.smk` (replace `get_fastq`, the inline samplesheet checks and `check_file`)
- Modify: `config/config.yaml` (replace the `trim:` block with the spec's block)
- Modify: `ribold` (`write_samples_template`)

**Interfaces:**

- Produces, in `_samples.py`:
  - `SAMPLE_NAME_RE = r"^[A-Za-z0-9_.-]+$"`
  - `parse_samples(df: pd.DataFrame, check_exists: bool = True) -> pd.DataFrame`.
    It returns a copy, with `path_to_R2` stripped (added as `""` if the
    column is absent) and a new `layout` column holding `"SE"`/`"PE"`. It
    raises `ValueError` (or `FileNotFoundError` for files) whose message
    names the offending sample(s).
  - `validate_trim_config(trim: dict, layouts: set[str]) -> None`. It raises
    `ValueError` when `pe_mode` is not in `{"merge", "r1"}`, or when `"SE"`
    is in `layouts` and `adapter_sequence == "auto"`.
- Produces, in `init.smk`:

  - globals `SAMPLESDF`, `SAMPLES`, `SAMPLENAME2GROUPNAME`,
    `SAMPLE2LAYOUT: dict[str, str]`
  - input functions `get_r1(wildcards) -> str`,
    `get_r2(wildcards) -> str` (`""` for SE) and
    `get_raw_fastqs(wildcards) -> list[str]` (R1 only for SE, R1 + R2 for PE)
  - `PE_MODE = config["trim"]["pe_mode"]`

- [ ] **Step 1: Write the failing tests** in `tests/test_samples.py`.
      Build DataFrames inline. Create real files with `tmp_path` for the
      existence checks, and use `check_exists=False` elsewhere. Import the
      module via `sys.path.insert(0, "workflow/scripts")`.

```python
def test_se_only_sheet_without_r2_column(): ...      # layout == ["SE","SE"], path_to_R2 == ["",""]
def test_pe_only(): ...                               # layout == ["PE"]
def test_mixed_sheet(): ...                           # layouts ["SE","PE"]
def test_whitespace_r2_is_se(): ...                   # path_to_R2 "  " -> layout "SE", path_to_R2 ""
def test_duplicate_sample_rejected(): ...             # ValueError, message contains the duplicated name
def test_bad_sample_name_rejected(): ...              # "s 1" and "s/1" -> ValueError naming them
def test_empty_group_rejected(): ...                  # ValueError
def test_missing_required_column(): ...               # no path_to_R1 -> ValueError mentioning "path_to_R1"
def test_missing_r2_file_rejected(tmp_path): ...      # R1 exists, R2 path does not -> FileNotFoundError naming sample
def test_invalid_pe_mode_rejected(): ...              # validate_trim_config({"pe_mode":"both","adapter_sequence":"ACGT"}, {"PE"})
def test_se_with_auto_adapter_rejected(): ...         # adapter "auto" + {"SE"} -> ValueError mentioning "adapter_sequence"
def test_pe_only_with_auto_adapter_ok(): ...          # adapter "auto" + {"PE"} -> no error
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `python -m pytest tests/test_samples.py -v`
Expected: FAIL with `ModuleNotFoundError: No module named '_samples'`.

- [ ] **Step 3: Implement `_samples.py`** with the two functions above. The
      required columns are `sampleName`, `groupName` and `path_to_R1`. Read
      values as `str`, call `.fillna("")` and strip whitespace before checking.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `python -m pytest tests/test_samples.py -v`
Expected: 12 passed.

- [ ] **Step 5: Wire `init.smk`.**

  1. Insert `SCRIPTS_DIR` into `sys.path`, then call `parse_samples` and
     `validate_trim_config(config["trim"], set(SAMPLESDF.layout))`.
  2. Add `SAMPLE2LAYOUT`, `PE_MODE`, `get_r1`, `get_r2` and
     `get_raw_fastqs`. Delete `get_fastq` and the old inline checks.
  3. Replace `config.yaml`'s `trim:` block with the spec's block, verbatim.
  4. Change `write_samples_template`'s header to
     `"sampleName\tgroupName\tpath_to_R1\tpath_to_R2\n"`.
  5. `preprocess.smk` still references `get_fastq`. Point those inputs at
     `get_r1` for now; Task 4 rewrites them.

- [ ] **Step 6: Write `tests/dryrun.sh`.** It is a bash script, called as
      `tests/dryrun.sh [se|pe|mixed|all]`, defaulting to `all`. For each layout
      it:

  1. makes `/scratch/$USER/ribold_dryrun/<layout>/`
  2. creates empty gzipped dummy FASTQs (`s1_R1.fastq.gz`, `s1_R2.fastq.gz`,
     `s2_R1.fastq.gz`)
  3. writes a `samples.tsv`. `se` is s1 and s2 as SE. `pe` is s1 as PE.
     `mixed` is s1 as PE and s2 as SE.
  4. runs `./ribold -w <dir> -m init -g hg38 -s <dir>/samples.tsv`,
     then `./ribold -w <dir> -m dryrun`

  It exits non-zero if any dryrun fails, and prints `DRYRUN OK: <layout>`
  for each layout that passes. Before each init it removes the old workdir.

- [ ] **Step 7: Run the dryruns**

Run: `bash tests/dryrun.sh all`
Expected: three `DRYRUN OK` lines. The stub rules from the scaffold still
run.

- [ ] **Step 8: Commit**

```bash
git add workflow/scripts/_samples.py tests/test_samples.py tests/dryrun.sh workflow/rules/init.smk workflow/rules/preprocess.smk config/config.yaml ribold
git commit -m "feat(init): support SE and PE sample sheets with layout detection"
```

---

### Task 2: Contaminant FASTA builder

**Files:**

- Create: `workflow/scripts/_build_contaminant_fasta.py`
- Create: `tests/test_build_contaminant_fasta.py`

**Interfaces:**

- Produces, in `_build_contaminant_fasta.py` (pure Python, no samtools
  dependency):
  - `Region = NamedTuple("Region", chrom=str, start=int, end=int, strand=str, name=str)`,
    0-based half-open
  - `gtf_regions(gtf_path: str, biotypes: set[str] | None = None) -> list[Region]`.
    It returns one region per `exon` row. Transcripts that have no exon rows
    fall back to their `transcript` row. `biotypes` filters on the
    `gene_type` attribute, and `None` keeps everything. `name` is
    `f"{gene_name or gene_id}|{chrom}:{start+1}-{end}({strand})"`. It reads
    `.gtf` and `.gtf.gz`.
  - `dedupe(regions: list[Region]) -> list[Region]`, which drops repeats of
    `(chrom, start, end, strand)` and keeps first-seen order
  - `check_contigs(regions: list[Region], contigs: set[str]) -> None`,
    which raises `ValueError("Contigs missing from host FASTA: chrA, chrB")`
    with names sorted and unique
  - `read_fai(fasta: str) -> dict[str, tuple[int, int, int, int]]`, which
    builds the `.fai` with `index_fasta` if it is missing
  - `index_fasta(fasta: str) -> str`
  - `fetch(fasta: str, fai: dict, chrom: str, start: int, end: int, strand: str) -> str`,
    which seeks via fai offsets and reverse-complements for `-`
  - `main(argv: list[str] | None = None) -> int`
- CLI: `--host-fasta PATH --gtf PATH [--gtf PATH ...] --host-gtf PATH --biotypes snoRNA,snRNA --rdna-fasta PATH --rdna-contig chrR --out PATH`.
  It writes all region sequences, then the whole `rdna_contig` as `>chrR`,
  with 60-column lines.

- [ ] **Step 1: Write the failing tests.** The fixture is a two-contig
      FASTA written in `tmp_path`:
  - `chr1`: `"AAAACCCCGGGGTTTT" * 4`
  - `chrR`: `"ACGT" * 10`
  - plus a small GTF string

```python
def test_plus_strand_exon_extracted(): ...        # exon chr1 5-8 "+" -> sequence "CCCC"
def test_minus_strand_reverse_complemented(): ... # exon chr1 1-4 "-" -> "TTTT"
def test_transcript_without_exons_falls_back(): ...# only gene+transcript rows -> one region from transcript row
def test_biotype_filter(): ...                    # gene_type snoRNA kept, protein_coding dropped with {"snoRNA"}
def test_dedupe_keeps_first(): ...                # same coords from two GTFs -> one region, first name kept
def test_missing_contigs_listed(): ...            # regions on chrX, chrY, chrX -> message "chrX, chrY"
def test_index_fasta_matches_samtools_layout(): ...# fai rows == ("chr1", 64, offset 6, 60, 61) style tuples for 60-col fasta
def test_main_writes_regions_then_rdna(tmp_path): ...# output headers in order, last header ">chrR", chrR sequence intact
def test_gzipped_gtf_read(tmp_path): ...          # same regions from .gtf.gz
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `python -m pytest tests/test_build_contaminant_fasta.py -v`
Expected: FAIL with `ModuleNotFoundError`.

- [ ] **Step 3: Implement the module** with the signatures above. Parse the
      attributes with a regex `(\S+) "([^"]*)"`.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `python -m pytest tests/test_build_contaminant_fasta.py -v`
Expected: 9 passed.

- [ ] **Step 5: Smoke-test on the real references.** This prints counts and
      does not keep the output.

Run:

```bash
R=/project/dremel_lab/workflows/reference_data/fasta_gtf
python -I workflow/scripts/_build_contaminant_fasta.py --host-fasta $R/hg38_basic.fa \
  --gtf $R/hg38_basic.rRNA_only.gtf --gtf $R/hg38_basic.chrM_tRNA.gtf --gtf $R/hg38.tRNAs.hg38chroms.gtf \
  --host-gtf $R/hg38_basic.gtf --biotypes snoRNA,snRNA --rdna-fasta $R/hg38.fa --rdna-contig chrR \
  --out /scratch/$USER/contam_smoke.fa && grep -c '>' /scratch/$USER/contam_smoke.fa && grep -A1 '>chrR' /scratch/$USER/contam_smoke.fa | head -2
```

Expected: a header count in the thousands, and a `>chrR` line followed by
sequence. Delete the smoke file afterwards.

- [ ] **Step 6: Commit**

```bash
git add workflow/scripts/_build_contaminant_fasta.py tests/test_build_contaminant_fasta.py
git commit -m "feat(reference): add contaminant FASTA builder for rRNA, tRNA and snoRNA"
```

---

### Task 3: Reference rules and scaffold cleanup

**Files:**

- Create: `workflow/rules/reference.smk`
- Create: `workflow/scripts/_fix_gtf.py` (copied verbatim from `/project/dremel_lab/workflows/pipelines/HAROLD/latest/workflow/scripts/_fix_gtf.py`)
- Delete: `workflow/rules/mrna_assembly.smk`
- Modify: `workflow/rules/align.smk` (delete `bowtie2_index` and `bowtie2_align`, leaving the file empty apart from its header; Task 5 fills it)
- Modify: `workflow/rules/count_matrix.smk` (point its input at the STAR BAM path from Task 5 so the DAG resolves; still a stub)
- Modify: `workflow/Snakefile` (includes, `PIPELINE_TARGETS`)
- Modify: `workflow/rules/init.smk` (add reference globals)
- Modify: `config/config.yaml` (add the `contaminants:` and `star:` blocks from the spec, update `containers:`, delete `mrna_assembly:` and `bowtie2_align:`)
- Modify: `config/rivanna/config.yaml` (replace the mrna_assembly and bowtie2 entries)

**Interfaces:**

- Produces, in `init.smk`:
  - `HOST_FA = join(FASTAS_GTFS_DIR, f"{HOST}.fa")`
  - `HOST_GTF = join(FASTAS_GTFS_DIR, f"{HOST}.gtf")`
  - `STAR_INDEX_DIR = join(REF_DIR, "star_index")`
  - `FIXED_GTF = join(REF_DIR, "ref.fixed.gtf")`
  - `CONTAM_FA = join(REF_DIR, "contaminants.fa")`
  - `CONTAM_IDX = join(REF_DIR, "contaminants")` (bowtie2 prefix)
  - `CONTAM_IDX_FILES = expand(CONTAM_IDX + ".{ext}.bt2", ext=["1","2","3","4","rev.1","rev.2"])`
- Produces, in `reference.smk`:

  - rule `create_star_index`, which outputs `join(STAR_INDEX_DIR, "SA")`
    and `FIXED_GTF`
  - rule `build_contaminant_index`, which outputs `CONTAM_FA` and
    `CONTAM_IDX_FILES`

- [ ] **Step 1: Write `create_star_index`.**

  - Container: `star_ucsc_cufflinks`.
  - Shell: `python -E {SCRIPTS_DIR}/_fix_gtf.py --ingtf HOST_GTF --outgtf FIXED_GTF`,
    then `STAR --runMode genomeGenerate --genomeDir <dir> --genomeFastaFiles HOST_FA --runThreadN {threads}`.
  - Do not pass a GTF at index time; it goes in at mapping time, as in
    HAROLD.
  - Wrap the input in `ancient()`.

- [ ] **Step 2: Write `build_contaminant_index`.**

  - Container: `bowtie2`. It needs `python3` for the builder script, so
    check first with
    `apptainer exec <sif> python3 --version`. If python3 is missing,
    split the step: run the builder under `star_ucsc_cufflinks` in a rule
    named `build_contaminant_fasta`, and run `bowtie2-build` under `bowtie2`.
  - Params come from `config["contaminants"]`. Shell:
    `python3 -I {SCRIPTS_DIR}/_build_contaminant_fasta.py ...`, then
    `bowtie2-build --threads {threads} CONTAM_FA CONTAM_IDX`.

- [ ] **Step 3: Update the config, containers and profile.**

  - Add `contaminants:` and `star:` exactly as the spec gives them.
  - Add containers `star`, `star_ucsc_cufflinks` and `ribowaltz`; remove
    `mrna_assembly`.
  - Profile, each with a one-line sizing comment:
    - `create_star_index`: threads 16, mem_mb 65536, runtime 240 (the human
      genome index needs about 32 GB)
    - `build_contaminant_index`: threads 8, mem_mb 16384, runtime 120

- [ ] **Step 4: Update the Snakefile.**

  - Drop the `mrna_assembly.smk` include and add
    `include: "rules/reference.smk"` before `preprocess.smk`.
  - Set `PIPELINE_TARGETS` to the trimmed FASTQs, the FastQC HTML,
    `join(STAR_INDEX_DIR, "SA")` and `CONTAM_IDX_FILES`. Later tasks
    replace these with the final targets.

- [ ] **Step 5: Run the dryruns**

Run: `bash tests/dryrun.sh all`
Expected: three `DRYRUN OK` lines, and the job list includes
`create_star_index` and `build_contaminant_index` once each.

- [ ] **Step 6: Commit**

```bash
git add -A workflow config
git commit -m "feat(reference): add STAR and contaminant index rules, drop mRNA assembly"
```

---

### Task 4: Preprocessing (FastQC, two-pass fastp trimming, contaminant removal)

**Files:**

- Modify: `workflow/rules/preprocess.smk` (rewrite all three rules)
- Create: `workflow/scripts/_trim_cmds.py`
- Create: `tests/test_trim_fastp.py`
- Modify: `config/rivanna/config.yaml`, `workflow/Snakefile`

**Interfaces:**

- Consumes: `get_raw_fastqs`, `get_r1`, `get_r2`, `SAMPLE2LAYOUT`,
  `PE_MODE` (Task 1), and `CONTAM_IDX_FILES`, `CONTAM_IDX` (Task 3).
- Produces:
  - `fastqc_raw` outputs `join(RESULTSDIR, "{sample}", "fastqc", "done.txt")`,
    a sentinel file, because the number of FastQC outputs depends on the
    layout. FastQC zips go in the same dir.
  - `trim_adapters` outputs:
    - `trimmed=temp(join(RESULTSDIR, "{sample}", "trim", "{sample}.trimmed.fastq.gz"))`
    - `json=join(RESULTSDIR, "{sample}", "trim", "{sample}.fastp.json")`
    - `html=join(RESULTSDIR, "{sample}", "trim", "{sample}.fastp.html")`
  - `remove_contaminants` outputs:
    - `clean=join(RESULTSDIR, "{sample}", "contaminants", "{sample}.clean.fastq.gz")`
    - `log=join(RESULTSDIR, "{sample}", "contaminants", "{sample}.bowtie2.log")`

**Trimming algorithm.** fastp's `--trim_tail` acts before adapter removal,
and its length filter acts before merging, so trimming runs in two passes.
Both passes happen in the one rule, in the `fastp` container.

- Pass 1 writes to a temp file under `$(dirname {output.trimmed})/pass1.fastq.gz`,
  using `--length_required 1 -q {qualified_quality_phred} -w {threads} -j {output.json} -h {output.html}`:
  - SE, or PE with `pe_mode: r1`: `-i R1 -o pass1 --adapter_sequence A --trim_front1 F`
  - PE with `pe_mode: merge`: `-i R1 -I R2 --merge --merged_out pass1 --trim_front1 F --trim_front2 T`,
    plus `--detect_adapter_for_pe` when `adapter_sequence_r2 == "auto"`,
    otherwise `--adapter_sequence A --adapter_sequence_r2 A2`.
    `trim_front2` removes the 3′ random bases of the insert, which sit at
    the 5′ end of R2.
- Pass 2: `-i pass1 -o {output.trimmed} --disable_adapter_trimming --disable_quality_filtering --trim_tail1 {T_or_0} --length_required {min_len} --length_limit {max_len} -j /dev/null -h /dev/null`.
  `T_or_0` is `0` for PE merge, because Pass 1 already handled it.
- Guard: count the reads in `{output.trimmed}` with
  `zcat | awk 'END{{print NR/4}}'`. If there are fewer than 10000, print
  `ERROR: sample {sample} has N reads after trimming (<10000); check trim.adapter_sequence and {output.json}`
  and `exit 1`.
- Choose the branch in a params lambda that returns a mode string,
  `"se"`, `"pe_merge"` or `"pe_r1"`. Do not decide it in Python string
  concatenation inside the shell.

- [ ] **Step 1: Write the failing integration tests** in
      `tests/test_trim_fastp.py`.
  - Mark them `@pytest.mark.skipif(shutil.which("apptainer") is None, ...)`.
  - Pull the fastp container to `/scratch/$USER/sif/fastp.sif` once, using
    a module-scoped fixture with `apptainer pull`.
  - Build synthetic reads in Python. Use a fixed 30-nt insert
    `INS = "ATGGCTAGCTAGGATCCGATCGATCGTACG"` and the adapter
    `AGATCGGAAGAGCACACGTCT`.
  - The shell commands under test come from a helper,
    `fastp_commands(mode, r1, r2, out, json, html, trim) -> list[str]`, in
    `workflow/scripts/_trim_cmds.py`. Have the rule call that same helper
    via `params`, so the test exercises the real command lines.

```python
def test_se_adapter_trimmed_to_insert(): ...                    # 50 reads INS+adapter (51 nt) -> all output reads == INS
def test_pe_merge_returns_insert_in_r1_orientation(): ...       # R1=INS+adapter, R2=revcomp(INS)+adapter -> merged reads == INS (not revcomp)
def test_pe_r1_mode_ignores_r2(): ...                           # same pair, mode pe_r1 -> reads == INS
def test_trim_front_and_tail_4n(): ...                          # SE read NNNN+INS+NNNN+adapter, F=4,T=4 -> INS
def test_length_window_drops_short_and_long(): ...              # inserts of 15 and 45 nt dropped, 30 kept
def test_min_reads_guard_fails_with_sample_name(tmp_path): ...  # run the guard snippet on 10 reads -> exit 1, stderr contains sample name
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `python -m pytest tests/test_trim_fastp.py -v`
Expected: FAIL with `ModuleNotFoundError: No module named '_trim_cmds'`.

- [ ] **Step 3: Implement `_trim_cmds.py`.**
      `fastp_commands(mode: str, r1: str, r2: str, out: str, json: str, html: str, trim: dict, threads: int = 1) -> list[str]`
      returns `[pass1_cmd, pass2_cmd]`, each built with `shlex.join`.
      `min_reads_guard(fastq: str, sample: str, json: str, min_reads: int = 10000) -> str`
      returns the guard shell snippet.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `python -m pytest tests/test_trim_fastp.py -v`
Expected: 6 passed. If the orientation test fails, stop and report it. The
spec's PE strand assumption depends on it.

- [ ] **Step 5: Write the three rules.**

  - `fastqc_raw`: `fastqc -t {threads} -o <dir> {input}`, then `touch` the
    sentinel.
  - `trim_adapters`: `{params.cmds[0]}`, then `{params.cmds[1]}`, then
    `{params.guard}`, then `rm -f` pass1.
  - `remove_contaminants`:
    `bowtie2 -p {threads} --very-sensitive -L 15 -x {CONTAM_IDX} -U {input} --un-gz {output.clean} --no-unal -S /dev/null 2> {output.log}`,
    then `cat {output.log}`. Keep the summary in the log, because MultiQC
    parses it.
  - Profile:
    - `fastqc_raw`: threads 4
    - `trim_adapters`: threads 8, mem_mb 16384
    - `remove_contaminants`: threads 16, mem_mb 16384, runtime 240
  - Snakefile targets: replace the trim and fastqc targets with
    `expand(clean)` and `expand(fastqc done.txt)`.

- [ ] **Step 6: Run the dryruns**

Run: `bash tests/dryrun.sh all`
Expected: three `DRYRUN OK` lines. In the `mixed` printout, the
`trim_adapters` shell for s1 contains `--merge` and the one for s2 does not.

- [ ] **Step 7: Commit**

```bash
git add workflow/rules/preprocess.smk workflow/scripts/_trim_cmds.py tests/test_trim_fastp.py workflow/Snakefile config/rivanna/config.yaml
git commit -m "feat(trim): add SE/PE fastp trimming and bowtie2 contaminant removal"
```

---

### Task 5: STAR alignment and CDS count matrix

**Files:**

- Modify: `workflow/rules/align.smk` (add `star_align`)
- Modify: `workflow/rules/count_matrix.smk` (rewrite `count_matrix`)
- Modify: `config/config.yaml` (`counting:` block per the spec, `feature_type: "CDS"`), `config/rivanna/config.yaml`, `workflow/Snakefile`

**Interfaces:**

- Consumes: `remove_contaminants` `clean` output (Task 4), and
  `STAR_INDEX_DIR`, `FIXED_GTF` (Task 3).
- Produces:

  - `star_align` outputs:
    - `bam=join(RESULTSDIR, "{sample}", "star", "{sample}.Aligned.sortedByCoord.out.bam")`
    - `bai=<bam>.bai`
    - `tx_bam=join(RESULTSDIR, "{sample}", "star", "{sample}.Aligned.toTranscriptome.out.bam")`
    - `log_final=join(RESULTSDIR, "{sample}", "star", "{sample}.Log.final.out")`
    - `gene_counts=join(RESULTSDIR, "{sample}", "star", "{sample}.ReadsPerGene.out.tab")`
  - `count_matrix` outputs:
    - `counts=join(RESULTSDIR, "counts", "ribold_cds_counts.tsv")`, with
      header `gene_id\t<sample1>\t<sample2>...` in `SAMPLES` order
    - `summary=join(RESULTSDIR, "counts", "ribold_cds_counts.featureCounts.summary")`,
      the raw featureCounts summary renamed, with sample names in its
      header, for MultiQC

- [ ] **Step 1: Write `star_align`.** Container: `star`. Use these STAR
      flags exactly; they are nf-core's ribo-seq settings plus the spec's
      stringency:

```
--genomeDir {STAR_INDEX_DIR} --readFilesIn {input.fq} --readFilesCommand zcat
--runThreadN {threads} --sjdbGTFfile {FIXED_GTF} --outFileNamePrefix <dir>/{sample}.
--outTmpDir {params.tmpdir} --alignEndsType EndToEnd --alignSJDBoverhangMin 1
--outFilterMultimapNmax {config[star][multimap_nmax]} --outFilterMismatchNmax {config[star][mismatch_nmax]}
--outSAMtype BAM SortedByCoordinate --outSAMattributes NH HI AS nM NM MD
--quantMode TranscriptomeSAM GeneCounts {config[star][extra_args]}
```

Follow it with `samtools index {output.bam}`. The `star` image includes
samtools; if it does not, index in the same rule under
`star_ucsc_cufflinks` as a separate rule, `index_bam`. Temp-dir handling
is in the Global Constraints. Profile: threads 16, mem_mb 65536,
runtime 240.

- [ ] **Step 2: Write `count_matrix`.**

  - Container: `featurecounts`.
  - Command:
    `featureCounts -T {threads} -t {feature_type} -g {attribute_type} -s {strandedness} {extra_args} -a {FIXED_GTF} -o <tmp>.txt {input.bams}`.
  - Then write `counts` with `tail -n +2 <tmp>.txt | cut -f1,7-`, replacing
    the header line with `gene_id` plus `SAMPLES` joined by tabs (passed as
    `params.header`).
  - Write `summary` with `sed` in the same way. Replace each BAM path in
    the header with its sample name.
  - Profile: threads 8, mem_mb 16384.

- [ ] **Step 3: Update the Snakefile targets.** Replace the `clean` targets
      with `counts`, and keep the fastqc targets.

- [ ] **Step 4: Run the dryruns**

Run: `bash tests/dryrun.sh all`
Expected: three `DRYRUN OK` lines. The `star_align` shell contains
`--alignEndsType EndToEnd` and `--outFilterMultimapNmax 1`.

- [ ] **Step 5: Commit**

```bash
git add workflow/rules/align.smk workflow/rules/count_matrix.smk workflow/Snakefile config
git commit -m "feat(align): add STAR genome/transcriptome alignment and CDS counts"
```

---

### Task 6: riboWaltz QC and MultiQC

**Files:**

- Create: `workflow/rules/qc.smk`
- Create: `workflow/scripts/_ribowaltz_qc.R`
- Modify: `workflow/Snakefile` (include `qc.smk`, final `PIPELINE_TARGETS`), `config/config.yaml` (`ribowaltz:` block), `config/rivanna/config.yaml`

**Interfaces:**

- Consumes: `star_align` `tx_bam`, `log_final` (Task 5), `FIXED_GTF`
  (Task 3), the fastp `json`, bowtie2 `log` and fastqc sentinel (Task 4),
  and the `count_matrix` `summary` (Task 5).
- Produces:

  - `ribowaltz_qc` outputs:
    - `frame=join(RESULTSDIR, "ribowaltz", "{sample}", "{sample}.frame_summary.tsv")`,
      with columns `sample frame n_psites pct status`, where `status` is
      `ok` or `low_counts`
    - `offsets=join(RESULTSDIR, "ribowaltz", "{sample}", "{sample}.psite_offsets.tsv")`
    - plus the four plot pairs named in the spec, which are not declared as
      outputs
  - `multiqc` outputs `join(RESULTSDIR, "multiqc", "multiqc_report.html")`
  - Final `PIPELINE_TARGETS` = `counts`, every `frame` and the MultiQC
    report.

- [ ] **Step 1: Write `_ribowaltz_qc.R`.** CLI:
      `Rscript _ribowaltz_qc.R <tx_bam> <gtf> <sample> <len_min> <len_max> <outdir>`.
      The steps are:

  1. Symlink the BAM into `tempdir()/<sample>.bam`, because `bamtolist`
     reads a folder.
  2. `annotation_dt <- create_annotation(gtfpath = gtf)`
  3. `reads_list <- bamtolist(bamfolder = dir, annotation = annotation_dt)`
  4. `length_filter(..., length_filter_mode = "custom", length_range = len_min:len_max)`
  5. If fewer than 1000 reads are in the CDS, write `status=low_counts`
     rows (frames 0–2, n 0, pct NA), write placeholder PNGs/PDFs with
     "insufficient CDS reads" text, write an empty offsets TSV with a
     header, and `quit(status = 0)`.
  6. Otherwise: `psite_offset <- psite(reads_list, flanking = 6, extremity = "auto")`,
     then `reads_psite_list <- psite_info(reads_list, psite_offset)`.
  7. Plots: `rlength_distr`, `frame_psite(..., region = "all")`,
     `metaprofile_psite(..., utr5l = 25, cdsl = 40, utr3l = 25)` and
     `region_psite`. Save each `$plot` with `ggsave` to `.png` and `.pdf`.
  8. Frame summary: for P-sites with `psite_region == "cds"`,
     frame = `psite_from_start %% 3`, then count and percentage.

  Check the column names against the installed riboWaltz 2.0. Run
  `apptainer exec <ribowaltz.sif> Rscript -e 'library(riboWaltz); ...'` on
  the test BAM first, and adjust names if they differ. Record any
  difference in a comment at the top of the script.

- [ ] **Step 2: Write the rules.**

  - `ribowaltz_qc`: container `ribowaltz`. Profile: threads 2,
    mem_mb 32768, runtime 120.
  - `multiqc`: container `multiqc`. Inputs are explicit lists: fastqc
    sentinels (pass their dirs), fastp `json`, bowtie2 `log`, STAR
    `log_final` and the featureCounts `summary`. Shell:
    `multiqc -f -o <dir> -n multiqc_report.html <list of dirs/files>`.
    Pass files, not `RESULTSDIR`, so stray files cannot create duplicate
    samples.

- [ ] **Step 3: Update the Snakefile.** Include `qc.smk` and set the final
      `PIPELINE_TARGETS`.

- [ ] **Step 4: Verify the low-count path.** Write a 10-read SAM by hand.
      Its `@SQ` headers are two protein-coding transcript IDs taken from
      `FIXED_GTF` in a dryrun workdir, with lengths from their exons. Place the
      reads in their CDS, then convert with `samtools view -b` in the
      `star_ucsc_cufflinks` container. Run the script on it in the `ribowaltz`
      container.
      Expected: exit 0, `frame_summary.tsv` shows `low_counts`, and all four
      PNGs exist.

- [ ] **Step 5: Run the dryruns**

Run: `bash tests/dryrun.sh all`
Expected: three `DRYRUN OK` lines, with `multiqc` scheduled once and
`ribowaltz_qc` once per sample.

- [ ] **Step 6: Commit**

```bash
git add workflow/rules/qc.smk workflow/scripts/_ribowaltz_qc.R workflow/Snakefile config
git commit -m "feat(qc): add riboWaltz P-site QC and MultiQC report"
```

---

### Task 7: Wrapper help, docs, changelog, version

**Files:**

- Modify: `ribold`:
  - `usage()`: remove the mRNA-assembly TODO lines
  - `main()`: remove the TODO comment
  - after init: print a warning to set `trim.adapter_sequence` in
    `config.yaml`
- Modify: `README.md` (status, usage, future-work list from the spec's out-of-scope section)
- Modify: `docs/inputs.qmd` (`samples.tsv` columns, SE/PE behaviour, `pe_mode`, adapter and 4N guidance)
- Modify: `docs/outputs.qmd` (the spec's output tree)
- Modify: `docs/usage.qmd` (init → edit config → dryrun → run)
- Modify: `CHANGELOG.md` (v0.1.0 "Added" entry), `VERSION` → `v0.1.0`

- [ ] **Step 1: Make the edits above.** The docs content comes from the
      spec's Inputs, Paired-end strategy and Outputs sections.
- [ ] **Step 2: Verify.**

Run: `./ribold -h | grep -c TODO; ./ribold -V; pre-commit run --all-files`
Expected: `0`, then `v0.1.0`, then all hooks pass.

- [ ] **Step 3: Commit**

```bash
git add ribold README.md docs CHANGELOG.md VERSION
git commit -m "docs: document v0.1.0 usage, inputs and outputs"
```

---

### Task 8: End-to-end validation on real data

**Files:**

- Create: `tests/data/README.md`. It records the SRA accessions used, the
  library kit and adapter, the subsampling command and the results.

**Prerequisite:** one human Ribo-seq SE run and one PE run, together with
their adapter sequences. Use runs the user supplies. Failing that, use
public GEO/SRA human Ribo-seq runs whose metadata states the 3′ adapter.
Subsample each to 2M reads (pairs) with
`seqtk sample -s 1` into `/scratch/$USER/ribold_testdata/`.

- [ ] **Step 1: Init and run.** Set up a workdir with a mixed sheet (SE
      sample + PE sample) and the correct adapter(s) in `config.yaml`. Then:

Run: `./ribold -w /scratch/$USER/ribold_e2e -m init -g hg38 -s <sheet>`, edit the config, then `./ribold -w /scratch/$USER/ribold_e2e -m run`
Expected: `pipeline.completed` exists in the workdir.

- [ ] **Step 2: Check the success criteria.**

Run:

```bash
W=/scratch/$USER/ribold_e2e/results
cat $W/ribowaltz/*/*.frame_summary.tsv
head -3 $W/counts/ribold_cds_counts.tsv
grep -E "Assigned|Unassigned_NoFeatures" $W/counts/ribold_cds_counts.featureCounts.summary
ls -la $W/multiqc/multiqc_report.html
```

Expected:

- each sample has one frame with `pct` > 50 and `status` `ok`
- the counts header is `gene_id<TAB><sample names>`
- `Assigned` is the largest category
- the report is non-empty
- the riboWaltz length-distribution PNG peaks at 28–30 nt (look at it)

- [ ] **Step 3: Check strand.** On the PE sample, rerun `count_matrix` by
      hand with `-s 2` into a scratch file.
      Expected: Assigned with `-s 1` is well above Assigned with `-s 2`. If not,
      record it in `tests/data/README.md` and flag it to the user; do not
      silently change the default.

- [ ] **Step 4: Write `tests/data/README.md`, then commit**

```bash
git add tests/data/README.md
git commit -m "test: record end-to-end validation for v0.1.0"
```
