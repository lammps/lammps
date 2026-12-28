#!/bin/bash
# Attach the packages of a LAMMPS feature or stable release to its draft on GitHub
#
# The packages must be in the given folder, or in the current one.  The manual
# of LAMMPS-GUI is downloaded from the release of LAMMPS-GUI that the packages
# contain.  Nothing is uploaded if a file is missing or damaged, or if the
# release is already published.  The other files in the folder, like the
# Windows installers without LAMMPS-GUI, are only for the download server.
# Afterwards, .github/release_checksums.sh creates the list of checksums.

dryrun=
if [ "$1" = "--dry-run" ]
then
    dryrun="echo"
    shift
fi
if [ $# -lt 1 ] || [ $# -gt 2 ]
then
    echo "usage: $0 [--dry-run] <release tag> [<folder with the packages>]"
    exit 1
fi
tag=$1
folder=${2:-.}
repo=lammps/lammps
version=${tag#*_}

cd "${folder}" || exit 1
if ! type gh > /dev/null 2>&1
then
    echo "Need the 'gh' command to run this script"
    exit 2
fi

draft=$(gh release view "${tag}" --repo ${repo} --json isDraft --jq .isDraft) || exit 3
if [ "${draft}" != "true" ] && [ -z "${dryrun}" ]
then
    echo "Release ${tag} is already published, so its files can no longer be changed"
    exit 3
fi

# the manual of the LAMMPS-GUI version that is included in the packages
gui=$(gh api -H "Accept: application/vnd.github.raw" \
         "repos/${repo}/contents/cmake/Modules/Packaging.cmake?ref=${tag}" \
         | sed -n 's/^ *GIT_TAG \(v[0-9.]*\) *$/\1/p')
if [ -z "${gui}" ]
then
    echo "No tag of a LAMMPS-GUI release in cmake/Modules/Packaging.cmake of ${tag}"
    exit 4
fi
gh release download "${gui}" --repo lammps/lammps-gui --clobber \
   --pattern "lammps-gui-${gui}.pdf" || exit 4

files=("lammps-src-${version}.tar.gz"
       "lammps-linux-x86_64-${version}.tar.gz"
       "LAMMPS-Linux-x86_64-GUI-${version}.flatpak"
       "LAMMPS-Linux-x86_64-GUI-${version}.tar.gz"
       "LAMMPS-macOS-multiarch-GUI-${version}.dmg"
       "LAMMPS-Win10-x64-GUI-${version}.exe"
       "Manual-${version}.pdf"
       "lammps-gui-${gui}.pdf")
bad=0
for file in "${files[@]}"
do
    if [ ! -s "${file}" ]
    then
        echo "Missing or empty: ${file}"
        bad=1
        continue
    fi
    case "${file}" in
        *.tar.gz) gzip -t "${file}" ;;
        *.pdf)    [ "$(head -c 5 "${file}")" = "%PDF-" ] ;;
        *)        true ;;
    esac || { echo "Damaged: ${file}"; bad=1; }
done
[ ${bad} -eq 0 ] || exit 5

ls -l "${files[@]}"
${dryrun} gh release upload "${tag}" --repo ${repo} --clobber "${files[@]}" || exit 6
echo
echo "Next step, in a checkout of LAMMPS with the key for the release tags:"
echo "bash .github/release_checksums.sh ${tag}"
