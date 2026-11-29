#!/bin/sh
set -eu

runtime_root="$1"
runner="$2"
shift 2

if [ -d "$runtime_root" ]; then
    runtime_root=$(CDPATH= cd -P "$runtime_root" && pwd)
fi
r_home="$runtime_root/runtime/R.framework/Resources"
if [ -d "$r_home" ]; then
    r_home=$(CDPATH= cd -P "$r_home" && pwd)
fi
if [ "$runner" = rscript ]; then
    r_exec="$1"
    shift
else
    r_exec="$r_home/bin/exec/R"
    if [ ! -x "$r_exec" ]; then
        echo "Missing packaged R executable: $r_exec" >&2
        exit 1
    fi
fi

script_path="$1"
shift

export ATOP_RUNTIME_ROOT="$runtime_root"
export ATOP_CPP_ENGINE_LIBRARY="${ATOP_CPP_ENGINE_LIBRARY:-$runtime_root/analysis/lib/atop_permutation_engine.so}"
export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 LC_CTYPE=en_US.UTF-8
export R_HOME="$r_home"
export R_LIBS="${ATOP_EXTRA_R_LIBS:+$ATOP_EXTRA_R_LIBS:}$r_home/library"
export R_LIBS_USER="$R_LIBS"
export R_SHARE_DIR="$r_home/share" R_INCLUDE_DIR="$r_home/include" R_DOC_DIR="$r_home/doc"
export PATH="$r_home/bin${PATH:+:$PATH}"
# macOS strips DYLD variables when starting the system shell.
inherited_dyld="${ATOP_R_DYLD_LIBRARY_PATH:-${DYLD_LIBRARY_PATH:-}}"
export DYLD_LIBRARY_PATH="$r_home/lib${inherited_dyld:+:$inherited_dyld}"
unset ATOP_R_DYLD_LIBRARY_PATH

if [ "$runner" = rscript ]; then
    exec "$r_exec" --vanilla "$script_path" "$@"
fi
exec "$r_exec" --no-echo --no-restore --vanilla --file="$script_path" --args "$@"
