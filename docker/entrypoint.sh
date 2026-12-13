#!/bin/bash
# Load OpenFOAM, give an unknown --user a name (OpenMPI wants one), stay in the working directory (/work),
# then run `flowbench <args>`; `bash`, `sh`, `python`, `pytest` or any OpenFOAM command run as given.
. /usr/lib/openfoam/openfoam2512/etc/bashrc >/dev/null 2>&1 || true

uid="$(id -u)"; gid="$(id -g)"
if [ "$uid" != 0 ] && ! getent passwd "$uid" >/dev/null 2>&1; then
    for lib in /usr/lib/"$(uname -m)"-linux-gnu/libnss_wrapper.so /usr/lib/libnss_wrapper.so; do
        if [ -e "$lib" ]; then
            export NSS_WRAPPER_PASSWD=/tmp/passwd.nss NSS_WRAPPER_GROUP=/tmp/group.nss HOME=/tmp/home USER=flowbench
            mkdir -p "$HOME"
            echo "flowbench:x:${uid}:${gid}:flowbench:${HOME}:/bin/bash" > "$NSS_WRAPPER_PASSWD"
            echo "flowbench:x:${gid}:" > "$NSS_WRAPPER_GROUP"
            export LD_PRELOAD="$lib"
            break
        fi
    done
fi

case "$1" in
    "") exec flowbench --help ;;
    flowbench|bash|sh|python|python3|pytest|*Foam|blockMesh|snappyHexMesh|checkMesh|foamRun) exec "$@" ;;
    *) exec flowbench "$@" ;;
esac
