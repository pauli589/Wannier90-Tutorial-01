#!/usr/bin/env bash
# Re-run Wannier90 from the two archived VASP interface matrices.
# Usage: bash replay.sh [new_directory_name]
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
root="$(cd -- "$(dirname -- "$0")" && pwd -P)"
src="$root/files"
ref="$root/reference"
job=${1:-replay}
if ! [[ "$job" =~ ^[a-zA-Z0-9][a-zA-Z0-9_.-]*$ ]]; then
    echo 'Give a new directory name, e.g. bash replay.sh replay2' >&2
    exit 2
fi
for p in python3 wannier90.x; do
    command -v "$p" >/dev/null || { echo "Missing: $p" >&2; exit 1; }
done
python3 -c 'import numpy, matplotlib; print("NumPy",numpy.__version__,"| Matplotlib",matplotlib.__version__)'
cd "$root"
mkdir -- "$job" || { echo "Use a new name, e.g. bash replay.sh replay2" >&2; exit 1; }
cd "$job"
echo "Output: $PWD"
mkdir 00_scf 03_check 04_valley
cp "$ref"/00_scf/EF.txt 00_scf/
for d in 03_check 04_valley; do cp "$ref"/"$d"/EIGENVAL "$d/"; done
for d in 01_bonds 02_sp3; do
    echo "===== $d / 6 x 6 x 6 ====="
    mkdir "$d"
    cd "$d"
    cp "$ref"/"$d"/{interface.win,wannier90.amn,wannier90.mmn,wannier90.eig} .
    # The compact archive does not ship real-space UNK files.
    sed '/^[[:space:]]*wannier_plot/d' "$src"/"$d"/post.win > post.win
    cat interface.win post.win > wannier90.win
    if [[ "$d" == 02_sp3 ]]; then
        python3 "$src"/compare_valence.py
        # These two deliberately invalid choices must fail the count check.
        for args in '15 9' '17 12'; do
            read -r outer frozen <<< "$args"
            rc=0
            python3 "$src"/windows.py "$outer" "$frozen" || rc=$?
            if [[ "$rc" != 2 ]]; then echo "Expected a counting failure, got $rc" >&2; exit 1; fi
        done
        python3 "$src"/windows.py 17 9
    fi
    wannier90.x wannier90 >run.log 2>&1 || { tail -n 12 run.log >&2; exit 1; }
    grep -F 'Wannierisation convergence criteria satisfied' wannier90.wout
    if [[ "$d" == 02_sp3 ]]; then
        grep -F 'Disentanglement convergence criteria satisfied' wannier90.wout
    fi
    grep -F 'All done' wannier90.wout
    grep 'Final Spread' wannier90.wout
    cd ..
done
# Use precomputed denser models only as comparisons. No VASP run here.
echo '===== Comparing against direct VASP and archived 10^3 / 12^3 models ====='
for d in 05_dense 06_dense12; do
    mkdir "$d"
    cp "$ref"/"$d"/wannier90_{hr.dat,wsvec.dat,band.kpt,band.dat} "$d/"
done
python3 "$src"/check.py
cd 02_sp3
echo '===== Same 6^3 matrices, new frozen upper limit ====='
python3 "$src"/windows.py 17 7.5
python3 "$src"/exercise.py 7.5
cd ..
echo "Done. Open $PWD/bands.png, valley.png and test_f075/exercise.png"

