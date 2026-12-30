#!/usr/bin/env python3
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _panel_runner import render_supp
render_supp(Path(__file__).stem+".png")
