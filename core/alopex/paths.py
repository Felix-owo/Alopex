"""Find the current installation independently of the working directory or nearby pipelines."""
import sys

_LOADED_MODULE_CODE = sys._getframe().f_code
from pathlib import Path

PIPELINE_ROOT = Path(__file__).resolve().parents[2]
CORE_ROOT = PIPELINE_ROOT / "core"
