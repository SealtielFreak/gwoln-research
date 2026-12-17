"""Build the English manuscript PDF. The style lives in .agents/skills/metaheuristic-paper-style."""
import runpy
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.argv = ["build_pdf.py", str(HERE), "--name", "lcgwo_en", *sys.argv[1:]]
runpy.run_path(str(HERE.parents[1] / ".agents/skills/metaheuristic-paper-style/scripts/build_pdf.py"), run_name="__main__")
