#
# Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
#

# Sync current images from a source Docker container registry to a target Singularity cache
# Usage (default Singularity cache; default source container registry):
# bash pull_singularity_images.sh
# Usage (alternative source repo):
# bash pull_singularity_images.sh asia
# bash pull_singularity_images.sh us
# Usage (alternative singularity cache and alternative source repo):
# SINGULARITY_CACHE=/path/to/cache bash pull_singularity_images.sh

# If no existing Singularity Cache, set to default
SINGULARITY_CACHE=${SINGULARITY_CACHE:-$HOME/.singularity/}

# Default source resgistry is in EU
SOURCE_REGISTRY="europe-docker.pkg.dev/cegx-releases/eu-prod"
SINGULARITY_PREFIX="${SOURCE_REGISTRY//\//-}-"

# If an alternative legitimate location is provided via $1, change the source registry
if [[ "$1" == "asia" || "$1" == "us" ]]
  then SOURCE_REGISTRY="${SOURCE_REGISTRY/eu/"$1"}"
       SINGULARITY_PREFIX="${SINGULARITY_PREFIX/eu/"$1"}"
fi

# Get image names from modules/*.nf files
grep container ../modules/* | awk '{print $3}' | cut -d: -f1 \
| sed -e 's/\"$params.registry\///' | sort | uniq | while read image
do 
  # Get image versions from conf/images_released_versions.config
  grep -P ${image}\\s+=\\s\"\\d ../conf/images_released_versions.config | awk '{print $3}' \
  | sed 's/\"//g' | while read version
  do
    if 
      [ -e ${SINGULARITY_CACHE}/${SINGULARITY_PREFIX}${image}-${version}.img ]; then
        echo "File '${SINGULARITY_PREFIX}${image}-${version}.img' already downloaded, skipping"
    else
      singularity pull --name ${SINGULARITY_CACHE}/${SINGULARITY_PREFIX}${image}-${version}.img docker://${SOURCE_REGISTRY}/${image}:${version}
      fi
  done
done       


