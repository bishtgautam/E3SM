#!/bin/bash
# Make juELM-scratch/e3sm-juelm: a clone of the laptop's e3sm-elmxx on branch
# bishtgautam/lnd/juliaelm (E3SM a899004464), with the submodules an ELM/juliaelm case needs.
set -exo pipefail
S=/Volumes/Lacie_GB/PNNL/for_data_transfer/e3sm/elmpy/juELM-scratch
SRC=/Users/gautam.bisht/projects/e3sm/elmpy/e3sm-elmxx
cd $S
git clone --branch bishtgautam/lnd/juliaelm $SRC e3sm-juelm
cd e3sm-juelm
git remote rename origin laptop
git remote add origin git@github.com:E3SM-Project/E3SM.git
git remote add bishtgautam git@github.com:bishtgautam/e3sm.git
for m in cime externals/ekat externals/mct externals/scorpio externals/scorpio_classic components/elm/src/external_models/fates components/elm/src/external_models/mpp components/elm/src/external_models/sbetr; do
  name=$(git config -f .gitmodules --get-regexp "^submodule\..*\.path$" | awk -v p="$m" "\$2==p{print \$1}" | sed -e "s/^submodule\.//" -e "s/\.path$//")
  ref=$SRC/.git/modules/$name
  if [ -d "$ref" ]; then
    git submodule update --init --reference "$ref" --dissociate "$m"
  else
    git submodule update --init "$m"
  fi
done
git submodule status
echo CLONE_DONE
