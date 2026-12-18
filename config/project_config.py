"""Central configuration for the MS research project."""

from pathlib import Path
import os

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]

PROJECT_ROOT = Path(
    os.environ.get(
        "MS_PROJECT_ROOT",
        str(REPOSITORY_ROOT)
    )
).expanduser().resolve()

DATA_DIR = PROJECT_ROOT / "data"
RESULTS_DIR = PROJECT_ROOT / "results"

EXTERNAL_VALIDATION_DIR = (
    PROJECT_ROOT / "external_validation"
)

MACHINE_LEARNING_DIR = (
    PROJECT_ROOT / "machine_learning"
)

NETWORK_DIR = PROJECT_ROOT / "network_biology"

MULTI_OMICS_DIR = PROJECT_ROOT / "multi_omics"

THERAPEUTIC_DIR = (
    PROJECT_ROOT / "therapeutic_discovery"
)

DOCKING_DIR = PROJECT_ROOT / "molecular_docking"

FINAL_DIR = PROJECT_ROOT / "final_integration"
