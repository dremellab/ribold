###################################################################################
# Function definitions
###################################################################################


def _logdir(rule_name):
    return join(RESULTSDIR, "logs", rule_name)


###################################################################################


def get_fastq(wildcards):
    return SAMPLESDF.loc[SAMPLESDF["sampleName"] == wildcards.sample, "path_to_fastq"].values[0]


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

# read in the samplesheet
MANIFEST_FILE = config.get("samples")
SAMPLESDF = pd.read_csv(MANIFEST_FILE, sep="\t", dtype=str).fillna("")

required_columns = ["sampleName", "groupName", "path_to_fastq"]
missing_columns = [col for col in required_columns if col not in SAMPLESDF.columns]
if missing_columns:
    print("Headers in the samplesheet:", [f'"{header}"' for header in SAMPLESDF.columns])
    raise ValueError(f"Missing required columns: {', '.join(missing_columns)}")

dup_mask = SAMPLESDF["sampleName"].duplicated(keep=False)
if dup_mask.any():
    dup_names = sorted(SAMPLESDF.loc[dup_mask, "sampleName"].astype(str).tolist())
    raise ValueError(f"Duplicate sampleNames found: {dup_names}")

SAMPLES = list(SAMPLESDF["sampleName"])

if (SAMPLESDF["groupName"].str.strip() == "").any():
    raise ValueError("Some sampleNames have empty groupName!")


def check_file(path):
    return path != "" and os.path.isfile(path) and os.access(path, os.R_OK)


SAMPLESDF["fastq_exists"] = SAMPLESDF["path_to_fastq"].apply(check_file)
if not SAMPLESDF["fastq_exists"].all():
    raise FileNotFoundError("Some path_to_fastq files are missing or not readable.")

SAMPLENAME2GROUPNAME = dict(zip(SAMPLESDF["sampleName"], SAMPLESDF["groupName"]))

if "workflow" in globals() and getattr(workflow, "dryrun", False):
    print("SAMPLES:", SAMPLES)
    print("SAMPLENAME2GROUPNAME:", SAMPLENAME2GROUPNAME)
    print("Initialization complete.")
###################################################################################
