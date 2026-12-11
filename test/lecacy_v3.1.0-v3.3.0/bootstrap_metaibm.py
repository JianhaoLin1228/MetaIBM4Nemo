from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PROJECT_ROOT = HERE.parents[1]          # test/<legacy folder> -> test -> the project root
METAIBM_DIR = PROJECT_ROOT / 'metaibm'


def ensure_metaibm_on_path() -> Path:
    for path in (str(PROJECT_ROOT), str(HERE.parent)):      # the project root (metaibm) and test/ (legacy_nemo: the NemoBackend fixtures of the legacy tests)
        if path not in sys.path:
            sys.path.insert(0, path)
    return METAIBM_DIR


ensure_metaibm_on_path()
