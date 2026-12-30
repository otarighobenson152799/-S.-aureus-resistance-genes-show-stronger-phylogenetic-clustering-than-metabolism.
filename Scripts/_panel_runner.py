#!/usr/bin/env python3
"""Shared runner: regenerate the full figure(s), then extract the requested panel."""
from pathlib import Path
import json, shutil, subprocess, sys
from PIL import Image

HERE=Path(__file__).resolve().parent
ROOT=Path(__file__).resolve().parents[3]
MASTERS=HERE/"masters"
PKG=ROOT/"Manuscript"/"Figures_Final_Ready"
CONFIG=json.loads((HERE/"panel_config.json").read_text())

def _run_master(rel):
    m=MASTERS/rel
    if not m.exists(): raise FileNotFoundError(m)
    subprocess.run([sys.executable,str(m)],cwd=str(ROOT),check=True)

def render_panel(name):
    cfg=CONFIG["panels"][name]
    for m in cfg["masters"]: _run_master(m)
    out=PKG/"Panels"/cfg["output"]
    if "crop" in cfg:
        im=Image.open(ROOT/cfg["crop_source"]); w,h=im.size
        x0,y0,x1,y1=[int(v*d) for v,d in zip(cfg["crop"],(w,h,w,h))]
        im.crop((x0,y0,x1,y1)).save(out)
    else:
        shutil.copy2(ROOT/cfg["source"],out)
    print("saved",out)

def render_supp(name):
    cfg=CONFIG["supplementary"][name]
    for m in cfg["masters"]: _run_master(m)
    out=PKG/"Supplementary"/cfg["output"]
    shutil.copy2(ROOT/cfg["source"],out)
    print("saved",out)

def render_table(name):
    cfg=CONFIG["tables"][name]
    _run_master(cfg["master"])
    for src,dst in cfg["outputs"]:
        shutil.copy2(ROOT/src,PKG/"Tables"/dst)
    print("saved table",name)
