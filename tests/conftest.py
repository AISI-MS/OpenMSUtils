import sys
from pathlib import Path

vendor = Path(__file__).resolve().parents[2] / "datasets" / "dna_td_ms2" / "vendor" / "OpenMSUtils"
sys.path.insert(0, str(vendor))
