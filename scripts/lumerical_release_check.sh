#!/usr/bin/env bash
# Licensed Lumerical release check (BEEF issue #32): the real-Lumerical tests and the solver
# comparisons against MEEP that the fake-lumapi unit tests cannot cover.
#
#   OUT=lumcheck scripts/lumerical_release_check.sh            # CPU set
#   OUT=lumcheck STEPS=gpu scripts/lumerical_release_check.sh  # Lumerical GPU run (GPU node), same OUT
#   python scripts/lumerical_release_summary.py lumcheck [--baseline lumcheck_prev/summary.json]
#
# Environment (never stored in the repo):
#   ANSYSLMD_LICENSE_FILE / BEEF_LUMERICAL_LICENSE   license server
#   LUMERICAL_DIR                                     install (…/v251/Lumerical)
#   BEEF_VARFDTD=1                                    also run varFDTD / MODE-licensed checks
#   MPIRUN                                            MEEP launcher, default "mpirun -n 8"
#   THREADS                                           Lumerical CPU threads, default 8
#   STEPS                                             subset, default "tests meep lum variants refl compare"
set -uo pipefail
OUT=${OUT:-lumcheck}
MPIRUN=${MPIRUN:-mpirun -n 8}
THREADS=${THREADS:-8}
RES=${RES:-20}
RES_1X2=${RES_1X2:-40}      # the 160 nm-core 1x2 MMI converges only from ~40 cells/um (6.4 cells per core)
STEPS=${STEPS:-tests meep lum variants refl compare}
HERE=$(cd "$(dirname "$0")/.." && pwd)
CMP="python $HERE/scripts/fdtdx_vs_meep.py --out $OUT --res $RES"
CMP1="python $HERE/scripts/fdtdx_vs_meep.py --out $OUT --res $RES_1X2"
export BEEF_LUMERICAL=1 BEEF_LUMERICAL_LICENSE=${BEEF_LUMERICAL_LICENSE:-${ANSYSLMD_LICENSE_FILE:-}}
mkdir -p "$OUT"
status=0
step() { echo "=== $*"; "$@" || { echo "FAILED: $*"; status=1; }; }
has() { [[ " $STEPS " == *" $1 "* ]]; }

if has tests; then
    step python -m pytest -q -p no:cacheprovider --runslow -m slow "$HERE/tests/test_lumerical_solver.py" \
        --junitxml "$OUT/pytest_lumerical.xml"
    if [[ "${BEEF_VARFDTD:-0}" == 1 ]]; then
        step python "$HERE/scripts/eme_lumerical_modes_check.py" --out "$OUT/eme_lumerical_modes_check.json"
    fi
fi
if has meep; then          # MEEP references (MPI)
    step $MPIRUN $CMP --solver meep --device mmi_2x2
    step $MPIRUN $CMP1 --solver meep --device mmi_1x2
    step $MPIRUN $CMP --solver meep --device mmi_2x2 --dispersive
fi
if has lum; then           # Lumerical CPU, uniform mesh
    step $CMP --solver lumerical --device mmi_2x2 --threads $THREADS
    step $CMP1 --solver lumerical --device mmi_1x2 --threads $THREADS
fi
if has gpu; then           # Lumerical GPU (run on a GPU node; compare once both sets are in OUT)
    step $CMP --solver lumerical --device mmi_2x2 --lum-backend gpu
fi
if has variants; then      # automatic mesh, dispersive materials, y symmetry
    step $CMP --solver lumerical --device mmi_2x2 --lum-mesh auto --threads $THREADS
    step $CMP --solver lumerical --device mmi_2x2 --dispersive --threads $THREADS
    step $CMP1 --solver lumerical --device mmi_1x2 --y-symmetry --threads $THREADS
fi
if has refl; then          # reflection of a real device, both solvers
    step $MPIRUN $CMP --solver meep --device mmi_1x2 --reflection
    step $CMP --solver lumerical --device mmi_1x2 --reflection --threads $THREADS
fi
if has compare; then
    step python "$HERE/scripts/fdtdx_vs_meep.py" --compare --no-plot --out "$OUT"
    step python "$HERE/scripts/lumerical_release_summary.py" "$OUT"
fi
exit $status
