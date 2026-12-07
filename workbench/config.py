"""Shared settings for the Workbench notebooks (All of Us Researcher Workbench, Controlled Tier v9).

Load it in the first cell of every notebook in notebooks/:

    %run ../config.py

`%run` puts the variables below into the notebook namespace and exports them to os.environ, so `%%bash` cells and
dsub commands can use `${inputs}`, `${srwgs_acaf_bgens}` and so on.
  * `inputs`, `outputs`, `finals` are gs:// paths (gsutil, dsub, pandas);
    `inputs_mount`, `outputs_mount`, `finals_mount` are the same folders through the gcsfuse mount of the bucket.
  * Per-analysis settings (ancestry group, phenotype, run tag) are set in each notebook.
"""

import os
import subprocess


# ------------------------------------------------------------------------------
# Workbench environment
# On Researcher Workbench 2.0 the workspace variables are exported in ~/.bashrc
# and are not always visible to the Jupyter kernel. Load any that are missing.
# ------------------------------------------------------------------------------
def _load_bashrc_exports(path="~/.bashrc"):
    try:
        with open(os.path.expanduser(path)) as f:
            for line in f:
                line = line.strip()
                if not line.startswith("export "):
                    continue
                name, _, value = line[len("export "):].partition("=")
                name = name.strip()
                if name and name != "PATH" and name not in os.environ:
                    os.environ[name] = value.strip().strip("'\"")
    except FileNotFoundError:
        pass


if "WORKSPACE_BUCKET" not in os.environ:
    _load_bashrc_exports()


def _env(name):
    value = os.environ.get(name)
    if value is None:
        print(f"WARNING: environment variable {name} is not set")
    return value


PROJECT = _env("GOOGLE_PROJECT")
DATASET = _env("WORKSPACE_CDR")
CDR_STORAGE_PATH = _env("CDR_STORAGE_PATH")
my_bucket = _env("WORKSPACE_BUCKET")
ARTIFACT_REGISTRY_DOCKER_REPO = _env("ARTIFACT_REGISTRY_DOCKER_REPO")
USER_NAME = (os.environ.get("OWNER_EMAIL") or "").split("@")[0].replace(".", "-")


# ------------------------------------------------------------------------------
# Mount points
# ------------------------------------------------------------------------------
WORKSPACE = "/home/jupyter/workspace"

# Workspace bucket mounted with gcsfuse
MOUNT_BUCKET = f"{WORKSPACE}/workspace-bucket"

# CDR bucket (Workbench mount or a manual gcsfuse mount; whichever exists)
_CDR_MOUNTS = [f"{WORKSPACE}/cdrv9/vwb-aou-datasets-controlled-v9/v9",
               f"{WORKSPACE}/cdr_mount/v9"]
MOUNT_CDR_STORAGE_PATH = next((p for p in _CDR_MOUNTS if os.path.exists(p)), _CDR_MOUNTS[0])


# ------------------------------------------------------------------------------
# Project folders in the workspace bucket
# ------------------------------------------------------------------------------
VERSION = "V9"

inputs = f"{my_bucket}/{VERSION}/01.general_inputs"
inputs_mount = f"{MOUNT_BUCKET}/{VERSION}/01.general_inputs"

outputs = f"{my_bucket}/{VERSION}/02.outputs"
outputs_mount = f"{MOUNT_BUCKET}/{VERSION}/02.outputs"

finals = f"{my_bucket}/{VERSION}/03.finals"
finals_mount = f"{MOUNT_BUCKET}/{VERSION}/03.finals"

# dsub scripts are copied here and job logs are written here
CODE_PATH = f"{my_bucket}/{VERSION}/codes"
# exome PLINK files for the gene-based tests (notebook 06)
exome_plink = f"{my_bucket}/{VERSION}/plink_exome"
exome_plink_mount = f"{MOUNT_BUCKET}/{VERSION}/plink_exome"
LOG_PATH = f"{my_bucket}/{VERSION}/logging"


# ------------------------------------------------------------------------------
# CDR genomic data (gs:// paths, for dsub --input)
# ------------------------------------------------------------------------------
AUXILARY_PATH = f"{CDR_STORAGE_PATH}/wgs/short_read/snpindel/aux"
Array_Path = f"{CDR_STORAGE_PATH}/microarray/plink"

srwgs_exome = f"{CDR_STORAGE_PATH}/wgs/short_read/snpindel/exome"
srwgs_exome_beds = f"{CDR_STORAGE_PATH}/wgs/short_read/snpindel/exome/plink_bed"
srwgs_exome_bgens = f"{CDR_STORAGE_PATH}/wgs/short_read/snpindel/exome/bgen"
srwgs_acaf_beds = f"{CDR_STORAGE_PATH}/wgs/short_read/snpindel/acaf_threshold/plink_bed"
srwgs_acaf_bgens = f"{CDR_STORAGE_PATH}/wgs/short_read/snpindel/acaf_threshold/bgen"

VAT_file = f"{AUXILARY_PATH}/vat/vat_complete.bgz.tsv.gz"
VAT_file_index = f"{AUXILARY_PATH}/vat/vat_complete.bgz.tsv.gz.tbi"

kindship = f"{AUXILARY_PATH}/relatedness/samples_relatedness.tsv"
related_samples = f"{AUXILARY_PATH}/relatedness/relatedness_flagged_samples.tsv"

# CDR files read directly by pandas (mounted paths)
dragen_polidy = f"{MOUNT_CDR_STORAGE_PATH}/wgs/short_read/snpindel/aux/qc/genomics_metrics.tsv"
ancestry_aou = f"{MOUNT_CDR_STORAGE_PATH}/wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv"


# ------------------------------------------------------------------------------
# Docker images for dsub jobs
# ------------------------------------------------------------------------------
# Docker Hub images, pulled through the Workbench Artifact Registry. regenie: REGENIE v4.0 + PLINK 2;
# allofus: PLINK 2, bcftools, FlashPCA2, R + susieR; ldsc, remeta and meta-saige: see ../docker/.
DOCKER_USER = "masoud09119790694"
REGENIE_IMAGE = f"{ARTIFACT_REGISTRY_DOCKER_REPO}/{DOCKER_USER}/regenie:latest"
ALLOFUS_IMAGE = f"{ARTIFACT_REGISTRY_DOCKER_REPO}/{DOCKER_USER}/allofus:latest"
LDSC_IMAGE = f"{ARTIFACT_REGISTRY_DOCKER_REPO}/{DOCKER_USER}/ldsc:1.0.1"
REMETA_IMAGE = f"{ARTIFACT_REGISTRY_DOCKER_REPO}/{DOCKER_USER}/regenie-remeta:v0.11.2"
META_SAIGE_IMAGE = f"{ARTIFACT_REGISTRY_DOCKER_REPO}/{DOCKER_USER}/meta-saige:e3c76a2"
SAIGE_IMAGE = f"{ARTIFACT_REGISTRY_DOCKER_REPO}/wzhou88/saige:1.5.1"


# ------------------------------------------------------------------------------
# Export every path above for %%bash cells and dsub
# ------------------------------------------------------------------------------
_EXPORTED = [
    "WORKSPACE", "MOUNT_BUCKET", "MOUNT_CDR_STORAGE_PATH", "USER_NAME",
    "inputs", "inputs_mount", "outputs", "outputs_mount", "finals", "finals_mount",
    "CODE_PATH", "LOG_PATH", "exome_plink", "exome_plink_mount",
    "AUXILARY_PATH", "Array_Path",
    "srwgs_exome", "srwgs_exome_beds", "srwgs_exome_bgens", "srwgs_acaf_beds", "srwgs_acaf_bgens",
    "VAT_file", "VAT_file_index", "kindship", "related_samples",
    "dragen_polidy", "ancestry_aou",
    "REGENIE_IMAGE", "ALLOFUS_IMAGE", "LDSC_IMAGE", "REMETA_IMAGE", "META_SAIGE_IMAGE", "SAIGE_IMAGE",
]
for _name in _EXPORTED:
    os.environ[_name] = str(globals()[_name])


# ------------------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------------------
def get_query(sql):
    """Run a BigQuery query and return a DataFrame. Uses the BigQuery Storage API when
    available and falls back to the standard API if it fails."""
    from pandas_gbq import read_gbq
    try:
        return read_gbq(sql, dialect="standard", use_bqstorage_api=True,
                        progress_bar_type="tqdm_notebook")
    except Exception:
        return read_gbq(sql, dialect="standard", use_bqstorage_api=False,
                        progress_bar_type="tqdm_notebook")


def job_status(job_ids):
    """dstat for one or more dsub job IDs, e.g. the variable captured by `%%bash --out job_ids`."""
    ids = job_ids.split()
    result = subprocess.run(
        ["dstat", "--provider", "google-batch", "--project", PROJECT, "--location", "us-central1",
         "--jobs", *ids, "--users", "*", "--status", "*"],
        capture_output=True, text=True)
    print(result.stdout or result.stderr)


def job_log(job_id, n=50):
    """Last n lines of a dsub job's logs written under LOG_PATH."""
    result = subprocess.run(f'gcloud storage cat "{LOG_PATH}/{job_id.strip()}-*" | tail -n {n}',
                            shell=True, capture_output=True, text=True)
    print(result.stdout or result.stderr)


def check_paths():
    """Report whether the bucket mounts and key CDR files are reachable from this VM."""
    for label, path in [("workspace bucket mount", MOUNT_BUCKET),
                        ("V9 inputs (mounted)", inputs_mount),
                        ("CDR mount", MOUNT_CDR_STORAGE_PATH),
                        ("DRAGEN QC metrics", dragen_polidy),
                        ("ancestry predictions", ancestry_aou)]:
        print(f"{'ok     ' if os.path.exists(path) else 'MISSING'}  {label}: {path}")


print(f"config loaded: bucket={my_bucket}, CDR={DATASET}, version={VERSION}")
