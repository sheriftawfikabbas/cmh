"""Put model/ on the import path for the paper scripts."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "model"))
sys.path.insert(1, str(Path(__file__).resolve().parent))
