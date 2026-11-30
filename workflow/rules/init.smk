###################################################################################
# Function definitions
###################################################################################


def _logdir(rule_name):
    return join(RESULTSDIR, "logs", rule_name)


###################################################################################


def get_r1(wildcards):
    return SAMPLESDF.loc[wildcards.sample, "path_to_R1"]


def get_r2(wildcards):
    return SAMPLESDF.loc[wildcards.sample, "path_to_R2"]


def get_raw_fastqs(wildcards):
    if SAMPLE2LAYOUT[wildcards.sample] == "PE":
        return [get_r1(wildcards), get_r2(wildcards)]
    return [get_r1(wildcards)]


###################################################################################


def _get_threads(rule_name, profile_config):
    """
    Return threads for a rule from profile_config.
    Falls back to default if not defined.
    """
    if (
        "set-resources" in profile_config
        and rule_name in profile_config["set-resources"]
        and "threads" in profile_config["set-resources"][rule_name]
    ):
        return profile_config["set-resources"][rule_name]["threads"]
    return profile_config["default-resources"]["threads"]


###################################################################################


def _get_runtime(rule_name, profile_config):
    """
    Return runtime (minutes) for a rule from profile_config.
    Falls back to default if not defined.
    """
    if (
        "set-resources" in profile_config
        and rule_name in profile_config["set-resources"]
        and "runtime" in profile_config["set-resources"][rule_name]
    ):
        return profile_config["set-resources"][rule_name]["runtime"]
    return profile_config["default-resources"].get("runtime", 240)


def _get_runtime_with_retries(rule_name, profile_config, attempt):
    """
    Return runtime (minutes) for a rule, doubling on each retry attempt.
    attempt=1 (first try) returns the base runtime; each subsequent
    Snakemake retry (see profile `restart-times`) doubles it.
    """
    return _get_runtime(rule_name, profile_config) * (2 ** (attempt - 1))


###################################################################################
###################################################################################

# Locate the cluster profile (set by the ribold wrapper via $PROFILE)
profile_path = join(Path(os.environ["PROFILE"]), "config.yaml")
with open(profile_path) as f:
    profile_config = yaml.safe_load(f)

WORKDIR = os.getcwd()
print(WORKDIR)
configfilepath = join(WORKDIR, "config.yaml")  # workflow config, not the cluster profile above
try:
    with open(configfilepath, "r") as f:
        config = yaml.safe_load(f)
except Exception as e:
    print(f"ERROR: File does not exist: {configfilepath}")
    print(f"ERROR: Error opening config file: {e}")
    sys.exit(1)

_is_unlock = "--unlock" in sys.argv
if not _is_unlock:
    print("Snakemake working directory:", WORKDIR)

TEMPDIR = config["tempdir"]
SCRIPTS_DIR = config["scriptsdir"]
RESOURCES_DIR = config["resourcesdir"]
FASTAS_GTFS_DIR = config["fastas_gtfs_dir"]
HOST = str(config.get("host", "")).strip()

REF_DIR = join(WORKDIR, "ref")
if not os.path.exists(REF_DIR):
    os.mkdir(REF_DIR)

RESULTSDIR = join(WORKDIR, "results")
if not os.path.exists(RESULTSDIR):
    os.mkdir(RESULTSDIR)
LOGSDIR = join(WORKDIR, "logs")
if not os.path.exists(LOGSDIR):
    os.mkdir(LOGSDIR)
TMPDIR = join(WORKDIR, "tmp")
if not os.path.exists(TMPDIR):
    os.mkdir(TMPDIR)

# strip trailing slashes if any
for varname in ["WORKDIR", "SCRIPTS_DIR", "RESOURCES_DIR", "FASTAS_GTFS_DIR", "REF_DIR", "TEMPDIR"]:
    globals()[varname] = globals()[varname].rstrip(r"\/")

# reference files (host FASTA/GTF from the shared fasta_gtf folder, built indices under REF_DIR)
if HOST == "":
    raise ValueError("host is not set in config.yaml; RIBOLD needs a host genome (e.g. hg38)")
HOST_FA = join(FASTAS_GTFS_DIR, f"{HOST}.fa")
HOST_GTF = join(FASTAS_GTFS_DIR, f"{HOST}.gtf")

# optional additives (ERCC, BAC16Insert, 4SU1) and viruses (e.g. NC_009333.1), comma-separated as in HAROLD;
# they are appended to the host to build the composite STAR reference (ref/ref.fa, ref/ref.gtf)
ADDITIVES = [a for a in str(config.get("additives", "") or "").replace(" ", "").split(",") if a]
VIRUSES = [v for v in str(config.get("viruses", "") or "").replace(" ", "").split(",") if v]
EXTRAS = ADDITIVES + VIRUSES
if len(set(EXTRAS)) != len(EXTRAS):
    raise ValueError(f"additives/viruses list a genome more than once: {EXTRAS}")
EXTRA_FAS = [join(FASTAS_GTFS_DIR, f"{e}.fa") for e in EXTRAS]
EXTRA_GTFS = [join(FASTAS_GTFS_DIR, f"{e}.gtf") for e in EXTRAS]
_missing_refs = [f for f in [HOST_FA, HOST_GTF] + EXTRA_FAS + EXTRA_GTFS if not os.path.exists(f)]
if _missing_refs:
    raise FileNotFoundError(f"reference files not found in {FASTAS_GTFS_DIR}: {_missing_refs}")

REF_FA = join(REF_DIR, "ref.fa")
REF_GTF = join(REF_DIR, "ref.gtf")
STAR_INDEX_DIR = join(REF_DIR, "star_index")
FIXED_GTF = join(REF_DIR, "ref.fixed.gtf")
CONTAM_FA = join(REF_DIR, "contaminants.fa")
CONTAM_IDX = join(REF_DIR, "contaminants")
CONTAM_IDX_FILES = expand(CONTAM_IDX + ".{ext}.bt2", ext=["1", "2", "3", "4", "rev.1", "rev.2"])

# read in and validate the samplesheet (see workflow/scripts/_samples.py)
sys.path.insert(0, SCRIPTS_DIR)
from _samples import parse_samples, validate_trim_config

MANIFEST_FILE = config.get("samples")
SAMPLESDF = parse_samples(pd.read_csv(MANIFEST_FILE, sep="\t", dtype=str))
validate_trim_config(config["trim"], set(SAMPLESDF["layout"]))
SAMPLESDF.index = SAMPLESDF["sampleName"]

SAMPLES = list(SAMPLESDF["sampleName"])
SAMPLENAME2GROUPNAME = dict(zip(SAMPLESDF["sampleName"], SAMPLESDF["groupName"]))
SAMPLE2LAYOUT = dict(zip(SAMPLESDF["sampleName"], SAMPLESDF["layout"]))
PE_MODE = config["trim"]["pe_mode"]

# optional translation efficiency (TE) against HAROLD RNA-seq CDS counts; off while rna_counts is empty
config.setdefault("te", {})
TE_RNA_COUNTS = str(config["te"].get("rna_counts", "") or "").strip()
TE_RNA_SAMPLES = str(config["te"].get("rna_samples", "") or "").strip()
RUN_TE = TE_RNA_COUNTS != ""
if RUN_TE:
    if TE_RNA_SAMPLES == "":
        raise ValueError("te.rna_counts is set but te.rna_samples is empty; give HAROLD's samples.tsv")
    if str(config["te"].get("library_size", "all")) not in ("all", "host"):
        raise ValueError(f"te.library_size must be 'all' or 'host', not {config['te'].get('library_size')!r}")
    _te_groups = set(pd.read_csv(TE_RNA_SAMPLES, sep="\t", dtype=str)["groupName"].str.strip())
    _te_paired = sorted(set(SAMPLENAME2GROUPNAME.values()) & _te_groups)
    if not _te_paired:
        raise ValueError(f"no groupName is shared between {MANIFEST_FILE} and {TE_RNA_SAMPLES}")
    _te_ref = str(config["te"].get("reference_group", "") or "").strip()
    if _te_ref and _te_ref not in _te_paired:
        raise ValueError(f"te.reference_group {_te_ref!r} is not in both sample sheets (paired: {_te_paired})")

# optional codon usage analysis (sequence based); off while codon.counts is empty. With te.rna_counts
# also set, codon usage is related to TE as well
config.setdefault("codon", {})
CODON_COUNTS = str(config["codon"].get("counts", "") or "").strip()
RUN_CODON = CODON_COUNTS != ""
RUN_CODON_TE = RUN_CODON and RUN_TE
if RUN_CODON:
    if len(VIRUSES) != 1:
        raise ValueError(f"codon analysis needs exactly one entry in viruses, got {VIRUSES}")
    if not os.path.exists(CODON_COUNTS):
        raise FileNotFoundError(f"codon.counts not found: {CODON_COUNTS}")
    if "deeptools" not in config["containers"]:
        raise ValueError('codon analysis needs containers.deeptools, e.g. "docker://seqinfomics/deeptools:3.5.6"')
    CODON_VIRUS_FA = join(FASTAS_GTFS_DIR, f"{VIRUSES[0]}.fa")
    CODON_VIRUS_GTF = join(FASTAS_GTFS_DIR, f"{VIRUSES[0]}.gtf")
    CODON_MOCK_COLS = [str(c) for c in config["codon"].get("mock_cols", ["mock_rep1", "mock_rep2"])]
    _codon_header = pd.read_csv(CODON_COUNTS, sep="\t", nrows=0).columns
    _codon_missing = [c for c in CODON_MOCK_COLS if c not in _codon_header]
    if _codon_missing:
        raise ValueError(f"codon.mock_cols {_codon_missing} are not columns of {CODON_COUNTS}")

if "workflow" in globals() and getattr(workflow, "dryrun", False):
    print("SAMPLES:", SAMPLES)
    print("SAMPLENAME2GROUPNAME:", SAMPLENAME2GROUPNAME)
    print("SAMPLE2LAYOUT:", SAMPLE2LAYOUT)
    print("HOST:", HOST, "ADDITIVES:", ADDITIVES, "VIRUSES:", VIRUSES)
    print("Initialization complete.")
###################################################################################
