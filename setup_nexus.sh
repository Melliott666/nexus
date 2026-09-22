#!/usr/bin/env bash

# WSL/Linux environment setup for the KingCRAB_Jaden Nexus project.
# This script is intended to be sourced:
#
#   source ~/nexus-KingCRAB-Jaden/setup_nexus.sh

# Locate the project from this script rather than the terminal's current folder.
NEXUS_SOURCE_DIR="$(
  cd -- "$(dirname -- "${BASH_SOURCE[0]}")" &&
  pwd
)"

export NEXUSDIR="$NEXUS_SOURCE_DIR"

# Geant4 installation already built and validated in this WSL distribution.
export G4INSTALL="$HOME/geant4-11.2.2-test/install"
export Geant4_DIR="$G4INSTALL/lib/cmake/Geant4"

GEANT4_SETUP="$G4INSTALL/bin/geant4.sh"

if [[ ! -f "$GEANT4_SETUP" ]]; then
  echo "ERROR: Geant4 setup file was not found:"
  echo "  $GEANT4_SETUP"
  echo
  echo "Set G4INSTALL to the correct installation before sourcing this file."
  return 1 2>/dev/null || exit 1
fi

source "$GEANT4_SETUP"

export PATH="$G4INSTALL/bin${PATH:+:$PATH}"

if [[ -d "$G4INSTALL/lib" ]]; then
  export LD_LIBRARY_PATH="$G4INSTALL/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
fi

if [[ -d "$G4INSTALL/lib64" ]]; then
  export LD_LIBRARY_PATH="$G4INSTALL/lib64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
fi

export CMAKE_PREFIX_PATH="$G4INSTALL${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}"

# Ubuntu system installation of GSL.
export GSL_PATH="/usr"

# Ubuntu stores the serial HDF5 build in these locations.
export HDF5_PATH="/usr"
export HDF5_INC="/usr/include/hdf5/serial"
export HDF5_LIB="/usr/lib/x86_64-linux-gnu/hdf5/serial"

if [[ ! -d "$HDF5_INC" || ! -d "$HDF5_LIB" ]]; then
  echo "ERROR: Ubuntu HDF5 development files were not found."
  echo "Install them with:"
  echo "  sudo apt install libhdf5-dev"
  return 1 2>/dev/null || exit 1
fi

# Source Nexus' standard project helper using an absolute path.
NEXUS_HELPER="$NEXUS_SOURCE_DIR/scripts/nexus_setup.sh"

if [[ -f "$NEXUS_HELPER" ]]; then
  source "$NEXUS_HELPER"
fi

# Ensure the helper cannot replace the correct project directory.
export NEXUSDIR="$NEXUS_SOURCE_DIR"

# Dedicated build and installation locations for this branch.
export NEXUS_BUILD_DIR="$NEXUS_SOURCE_DIR/build-g4-11.2.2"
export NEXUS_INSTALL="$HOME/nexus-KingCRAB-Jaden-install"

export PATH="$NEXUS_INSTALL/bin${PATH:+:$PATH}"

echo "Nexus WSL environment is ready."
echo "  Source directory: $NEXUSDIR"
echo "  Build directory:  $NEXUS_BUILD_DIR"
echo "  Install prefix:   $NEXUS_INSTALL"
echo "  Geant4:           $G4INSTALL"
echo "  GSL:              $GSL_PATH"
echo "  HDF5 includes:    $HDF5_INC"
echo "  HDF5 libraries:   $HDF5_LIB"
