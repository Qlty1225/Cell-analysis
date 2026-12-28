"""Launch the research CLI, including from a fresh interpreter with no third-party packages."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from liverbio_suite.repro.cli import main

if __name__ == "__main__":
    raise SystemExit(main())
