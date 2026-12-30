#!/bin/bash
# Inventory all tools + versions used in the S. aureus project
OUT=results/tool_versions_${CONDA_DEFAULT_ENV:-base}_$(date +%Y%m%d_%H%M).txt

{
echo "═══════════════════════════════════════════════════════════════════"
echo "  S. aureus PROJECT — TOOL VERSION INVENTORY"
echo "  Generated: $(date)"
echo "  Host: $(hostname)"
echo "═══════════════════════════════════════════════════════════════════"
echo

# ---------- system ----------
echo "── SYSTEM ─────────────────────────────────────────────────────────"
echo "OS:       $(lsb_release -ds 2>/dev/null || cat /etc/os-release | grep PRETTY | cut -d= -f2)"
echo "Kernel:   $(uname -r)"
echo "CPU:      $(lscpu | awk -F: '/Model name/{gsub(/^ +/,"",$2); print $2}')"
echo "Cores:    $(nproc) logical"
echo "RAM:      $(free -g | awk '/Mem:/{print $2" GB"}')"
echo

# ---------- conda ----------
echo "── CONDA ──────────────────────────────────────────────────────────"
if command -v conda >/dev/null 2>&1; then
  echo "conda:    $(conda --version 2>/dev/null)"
  echo "envs:     $(conda env list | awk 'NR>2 && $1!~/^#/{printf "%s ", $1}')"
  echo "active:   ${CONDA_DEFAULT_ENV:-none}"
else
  echo "conda:    NOT FOUND"
fi
echo

# ---------- helper: print version of a command ----------
ver() {
  local cmd="$1"; local vflag="${2:---version}"
  local p; p=$(command -v "$cmd" 2>/dev/null)
  if [ -n "$p" ]; then
    local v
    v=$("$cmd" $vflag 2>&1 | head -1 | tr -s ' ')
    printf "  %-22s %-45s %s\n" "$cmd" "$p" "$v"
  else
    printf "  %-22s %-45s %s\n" "$cmd" "NOT FOUND" ""
  fi
}

echo "── BIOINFORMATICS TOOLS (PATH) ────────────────────────────────────"
printf "  %-22s %-45s %s\n" "TOOL" "PATH" "VERSION"
printf "  %-22s %-45s %s\n" "----" "----" "-------"

# Data acquisition / QC / annotation
ver datasets          --version
ver bakta             --version
ver quast.py          --version
ver checkm2           --version

# Pangenome
ver panaroo           --version
ver cd-hit            -h 2>/dev/null || true

# AMR / MLST / mec
ver amrfinder         --version
ver amrfinderplus     --version
ver mlst              --version
ver blastn            -version
ver makeblastdb       -version

# Alignment / phylogeny
ver mafft             --version
ver iqtree            --version
ver iqtree2           --version
ver VeryFastTree      -h
ver veryfasttree      -h
ver FastTree          -h

# HyPhy selection
ver hyphy             --version
ver hyphy             -v
ver HYPHYMP           --version

# Metabolic modelling
ver carve             --version
ver diamond           --version
ver prodigal          --version

# Read handling (blocked GD5 path)
ver prefetch          --version
ver fasterq-dump      --version
ver minimap2          --version
ver samtools          --version

echo
echo "── PYTHON ─────────────────────────────────────────────────────────"
echo "python3:  $(python3 --version 2>&1)"
echo "which:    $(command -v python3)"

echo
echo "  Python packages:"
for pkg in cobra reframed python-libsbml pandas numpy scipy biopython Bio \
           carveme memote cobra-core; do
  v=$(python3 -c "import importlib.metadata as m; print(m.version('$pkg'))" 2>/dev/null)
  [ -n "$v" ] && printf "    %-22s %s\n" "$pkg" "$v" || \
    printf "    %-22s %s\n" "$pkg" "not installed"
done

echo
echo "── R ──────────────────────────────────────────────────────────────"
if command -v Rscript >/dev/null 2>&1; then
  echo "Rscript:  $(command -v Rscript)"
  Rscript -e 'cat("R:        ", R.version.string, "\n", sep="")'
  echo
  echo "  R packages:"
  Rscript -e '
    pkgs <- c("ape","caper","phytools","fastphylosig","ggtree","treeio",
              "ggtreeExtra","ggnewscale","ggplot2","tidytree","dplyr","tidyr",
              "patchwork","BiocManager")
    for (p in pkgs) {
      v <- tryCatch(as.character(packageVersion(p)), error=function(e) "not installed")
      cat(sprintf("    %-22s %s\n", p, v))
    }
  '
else
  echo "Rscript:  NOT FOUND"
fi

echo
echo "── SOLVERS ────────────────────────────────────────────────────────"
echo "  LP/MILP solvers (for CarveMe/COBRApy):"
python3 - <<'PY' 2>/dev/null
try:
    import reframed
    print("    reframed solvers:", reframed.solvers)
except Exception as e:
    print("    reframed: not available —", e)
try:
    import cobra
    print("    cobra default solver:", cobra.util.solver.solver)
except Exception as e:
    print("    cobra: not available —", e)
PY

echo
echo "── SYSTEM PACKAGES (apt) ──────────────────────────────────────────"
for p in r-base-core lm-sensors ipmitool glpk-utils libglpk-dev swig; do
  v=$(dpkg -s "$p" 2>/dev/null | awk '/^Version:/{print $2}')
  printf "  %-22s %s\n" "$p" "${v:-not installed}"
done

echo
echo "── PIP / CONDA LIST SNAPSHOT ──────────────────────────────────────"
echo "  (pip freeze of active env — head 50)"
python3 -m pip freeze 2>/dev/null | head -50 | sed 's/^/    /'

echo
echo "═══════════════════════════════════════════════════════════════════"
echo "  Written to: $OUT"
echo "═══════════════════════════════════════════════════════════════════"
} | tee "$OUT"
