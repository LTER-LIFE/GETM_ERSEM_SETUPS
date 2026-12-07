#!/bin/sh
# POSIX-compliant shell script to automate cloning of BFM, GOTM, GETM, FABM sources
# Mode 1: clean + clone
# Mode 2: compile only (keep git repositories)

echo "==========================================="
echo " BFM / GOTM / GETM / FABM setup"
echo "==========================================="
echo "Choose an action:"
echo "1) Clean + clone all git repositories"
echo "2) Compile only (keep existing repositories)"
echo "-------------------------------------------"
printf "Enter choice [1-2]: "
read ACTION

SET="$HOME/home/GETM_ERSEM_SETUPS"
EMO="$SET/EMOWAD"                        # setup folder (git)
BLD="$HOME/home/EMOWAD_build"            # sources, builds (not in git)
SRC="$BLD/sources"
JV=/export/lv1/user/jvandermolen/home
export BFMDIR="$SRC/BFM_2024_test/bfm-git-2024"
export GOTMDIR="$SRC/gotm-git"
export GOTM_BASE="$GOTMDIR"
export GETM_BASE="$SRC/getm-git"
export FABMDIR="$HOME/home/fabm-git/fabm"   # shared with 2016, only read
export FABM_BASE="$FABMDIR"
export GOTM_BUILD_DIR="$BLD/build/gotm"
export install_prefix="$BLD/local/getm"

[ -z "$ACTION" ] && ACTION=0

###############################################################################
# BASIC CHECK: SSH ACCESS (needed for cloning)
###############################################################################
check_ssh(){
echo "Checking SSH access to GitHub..."
if ! ssh -T git@github.com 2>&1 | grep -q "successfully authenticated"; then
    echo "ERROR: SSH authentication to GitHub failed."
    echo "Make sure your SSH key is added to GitHub and ssh-agent is running."
    exit 1
fi
echo "SSH authentication OK."
}


cleanup_repos() {
    rm -rf "$SRC" "$BLD/build" "$BLD/local" "$BLD/tools"
}

clone_repos() {
    mkdir -p "$SRC"; cd "$SRC" || exit 1
    git clone git@github.com:LTER-LIFE/BFM_2024_test.git || exit 1
    git clone -b master_20210107_couplingGETM_20240806 "$JV/gotm-git/code" gotm-git || exit 1
    for s in fabm flexout stim; do
        rsync -a "$JV/gotm-git/code/extern/$s/" "gotm-git/extern/$s/"
    done
    (cd gotm-git && git apply "$SRC/BFM_2024_test/patches/gotm_solar_day_length.patch") || exit 1
    git clone -b iow_20200609_bfm_20240805 "$JV/getm_IOW_git/code" getm-git || exit 1
}

apply_source_updates(){
    find "$BFMDIR/src" -name .files -delete
}

compile_models(){
    apply_source_updates
    rm -rf "$BLD/build" "$BLD/local" "$BLD/tools"

    mkdir -p "$GOTM_BUILD_DIR" "$BLD/local/gotm"
    cd "$GOTM_BUILD_DIR" || exit 1
    cmake "$GOTMDIR" -DFABM_BASE="$FABMDIR" -DGOTM_USE_BFM=ON \
          -DCMAKE_INSTALL_PREFIX="$BLD/local/gotm" || exit 1
    make install || exit 1

    mkdir -p "$BLD/tools/getm/build"; cd "$BLD/tools/getm/build" || exit 1
    cp "$SET/Container_dependency/getm_configure.sh" . && chmod +x getm_configure.sh
    ./getm_configure.sh || exit 1

    cd "$EMO" || exit 1
    mkdir -p bin
    ./compile_all_git
}

###############################################################################
# MAIN DISPATCH
###############################################################################
case "$ACTION" in
  1)
    check_ssh
    cleanup_repos
    clone_repos
    compile_models
    ;;
  2)
    compile_models
    ;;
  *)
    echo "Invalid choice. Exiting."
    exit 1
    ;;
esac

# Run the script by:
# Make it executable:
# chmod +x setup_3Dmodels.sh
# ./setup_3Dmodels.sh
