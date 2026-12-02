from datetime import datetime, timezone
from pathlib import Path

SEED = 20261117
N_BOOT = 10000
T_YEARS = 47000
GEN_YEARS = 29
MU_CPG = 9.72e-8
CPG_FOLD = 9.5
MU_NONCPG = MU_CPG / CPG_FOLD
MU_GENOME = 1.29e-8
G = round(T_YEARS / GEN_YEARS)

ROOT = Path(__file__).resolve().parent.parent
DATA_RAW = ROOT / "data_raw"
DATA_WORK = ROOT / "data_work"
SCRIPTS = ROOT / "scripts"
RESULTS = ROOT / "results"
TABLES = RESULTS / "tables"
FIGURES = RESULTS / "figures"
LOGS = ROOT / "logs"
SLURM = ROOT / "slurm"
DECISION_LOG = LOGS / "decision_log.md"
PAPER_NOTES = LOGS / "paper_notes.md"
REQUIREMENTS = LOGS / "requirements_frozen.txt"
CHECKSUMS = LOGS / "checksums.tsv"


def log(msg):
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    with DECISION_LOG.open("a", encoding="utf-8") as stream:
        print(f"{timestamp} | {msg}", file=stream)
