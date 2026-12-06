#!/usr/bin/env python3
from pathlib import Path
import runpy, sys
code = Path(__file__).resolve().parent / "13_figure2_code"
sys.path.insert(0, str(code))
sys.argv[0] = str(code / "__main__.py")
runpy.run_path(sys.argv[0], run_name="__main__")
