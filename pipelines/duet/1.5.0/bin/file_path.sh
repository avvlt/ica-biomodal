#!/bin/bash
#
# Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
#
# This script moves non-script files into the nextflow process PATH
# so that they can be used by the pipeline.
# It takes a list of files as positional arguments and copies them

# Get the directory of the script
SCRIPT_DIR=$( cd -- "$( dirname -- "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )

# Loop through all positional arguments
for ARG in "$@"; do
  # Construct the path to the configuration file
  CONF_FILE_PATH="${SCRIPT_DIR}/$ARG"

  # Check if the file exists before copying
  if [ -e "$CONF_FILE_PATH" ]; then
    cp "$CONF_FILE_PATH" .
    echo "Copied $ARG"
  else
    echo "File $ARG not found in $SCRIPT_DIR"
  fi
done