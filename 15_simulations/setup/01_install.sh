#!/usr/bin/env bash
# One-time install, run inside Linux or WSL Ubuntu. Everything goes into ~/miniforge3.
set -e
if [ ! -d ~/miniforge3 ]; then
  # set MINIFORGE_INSTALLER to a downloaded Miniforge3 installer (https://github.com/conda-forge/miniforge)
  [ -f ~/mf.sh ] || cp "${MINIFORGE_INSTALLER:?set MINIFORGE_INSTALLER}" ~/mf.sh
  bash ~/mf.sh -b -p ~/miniforge3 && rm ~/mf.sh
fi
source ~/miniforge3/etc/profile.d/conda.sh
conda --version
# GPU build of GROMACS from conda-forge, plus tools to build PFAS topologies (AmberTools/antechamber, acpype) and boxes (packmol)
if ! conda env list | grep -q "^md "; then
  conda create -y -n md -c conda-forge "gromacs=2024.*=nompi_cuda*" ambertools acpype openbabel packmol numpy matplotlib
fi
conda activate md
gmx --version | grep -E "GROMACS version|GPU support|CUDA runtime|SIMD"
