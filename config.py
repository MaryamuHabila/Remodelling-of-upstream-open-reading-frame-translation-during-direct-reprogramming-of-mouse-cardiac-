# Paths to the export folders. By default the bundle looks for the folders '1' and 'eirnabio'
# in the folder above it, then two folders above it (e.g. .../New/Manuscripts_new/icm_translation_v4
# finds .../New/1 and .../New/eirnabio). To set them by hand, replace the two lines at the bottom.
from pathlib import Path
_HERE = Path(__file__).resolve().parent
_BASE = next((p for p in [_HERE.parent, _HERE.parent.parent, _HERE.parent.parent.parent]
              if (p / "1").is_dir() and (p / "eirnabio").is_dir()), _HERE.parent)
QC_DIR = str(_BASE / "1")          # Data Quality exports
EB_DIR = str(_BASE / "eirnabio")   # all other exports
