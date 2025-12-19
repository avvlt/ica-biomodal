#!/bin/bash

#
# Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
#

###############################################################################
# START - CLIENT CONFIGURATION
###############################################################################

# Update the variables below to match your environment, or answer the prompts
REGION=
DOCKER_REGION=
ACCOUNT_ID=
PIPELINE_BASE_DIRECTORY=${HOME}/singleshot-1.0.1
###############################################################################
# END - CLIENT CONFIGURATION
###############################################################################

echo "Creating the Elastic Container Registry (ECR) for the Nextflow pipeline"

[[ ! -z "$REGION" ]] && echo "Using AWS region ${REGION}" || read -p "Enter AWS region (example: 'us-west-2'): " REGION
[[ ! -z "$DOCKER_REGION" ]] && echo "Using Docker region ${DOCKER_REGION}" || read -p "Enter Docker region (asia, us or eu): " REGION
[[ ! -z "$ACCOUNT_ID" ]] && echo "Using AWS account ID ${ACCOUNT_ID}" || read -p "Enter AWS account ID: " ACCOUNT_ID
[[ ! -z "$PIPELINE_BASE_DIRECTORY" ]] && echo "Using pipeline directory ${PIPELINE_BASE_DIRECTORY}" || read -p "Enter the location of the pipeline scripts: " PIPELINE_BASE_DIRECTORY
aws ecr get-login-password --region ${REGION} | docker login --username AWS --password-stdin ${ACCOUNT_ID}.dkr.ecr.${REGION}.amazonaws.com

REGISTRY=${ACCOUNT_ID}.dkr.ecr.${REGION}.amazonaws.com

# Get image names from modules/*.nf files
grep container ${PIPELINE_BASE_DIRECTORY}/modules/* | awk '{print $3}' | cut -d: -f1 | sed -e 's/\"$params.registry\///' | sort | uniq | while read image
do 
  # Get image versions from conf/images_released_versions.config
  grep -P ${image}\\s+=\\s\"\\d ${PIPELINE_BASE_DIRECTORY}/conf/images_released_versions.config | awk '{print $3}' | sed 's/\"//g' | while read version
  do
    echo "Processing module ${image}:${version}"

    aws ecr create-repository \
        --repository-name ${image} \
        --image-scanning-configuration scanOnPush=true \
        --region ${REGION}

    docker pull ${DOCKER_REGION}-docker.pkg.dev/cegx-releases/${DOCKER_REGION}-prod/${image}:${version}
    docker tag ${DOCKER_REGION}-docker.pkg.dev/cegx-releases/${DOCKER_REGION}-prod/${image}:${version} ${ACCOUNT_ID}.dkr.ecr.${REGION}.amazonaws.com/${image}:${version}
    docker push ${ACCOUNT_ID}.dkr.ecr.${REGION}.amazonaws.com/${image}:${version}
  done
done   

echo "Listing the ECR repositories"
aws ecr describe-repositories --query "repositories[].repositoryName" --output text --region ${REGION}
