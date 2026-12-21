import sys
from pathlib import Path


ROOT_DIR = Path(__file__).resolve().parents[1]
if not sys.path or sys.path[0] != str(ROOT_DIR):
    sys.path.insert(0, str(ROOT_DIR))

from mesh_framework.cli import main


if __name__ == "__main__":
    main()
