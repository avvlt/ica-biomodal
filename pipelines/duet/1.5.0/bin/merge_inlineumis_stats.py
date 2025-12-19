#!/venv/bin/python
#
# Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
#
import os
import pandas as pd
from glob import glob

# Find all CSV files in the directory
csv_files_all = glob("*all*.csv")
# Find all CSV files in the directory
csv_files_resolved = glob("*resolved*.csv")


# Initialize an empty dictionary
dataframes = {}

# Loop over the list of CSV files
for csv_file in csv_files_all:
    # Get the base name of the file
    base_name = os.path.basename(csv_file)[:-4]
    base_name = base_name.replace("_inline_umi_stats_all_r2", "_R2")
    base_name = base_name.replace("_inline_umi_stats_all_r1", "_R1")
    name, sample, lane, read = base_name.split("_")
    # Load the file into a DataFrame
    dataframe = pd.read_csv(csv_file)

    dataframe["sample_name"] = name + "_" + sample
    dataframe["lane"] = lane
    dataframe["read"] = read
    # Add the DataFrame to the dictionary
    dataframes[base_name] = dataframe

# concatenate all dataframes
merged_dataframe = pd.concat(dataframes.values())
# Put sample_name, lane, and read as the first three columns
cols = ["sample_name", "lane", "read"] + [
    col
    for col in merged_dataframe.columns
    if col not in ["sample_name", "lane", "read"]
]
# save
merged_dataframe[cols].to_csv("inline_umistats_all_merged.csv", index=False)


# Initialize an empty dictionary
dataframes = {}

# Loop over the list of CSV files
for csv_file in csv_files_resolved:
    # Get the base name of the file
    base_name = os.path.basename(csv_file)[:-4]
    base_name = base_name.replace("_inline_umi_stats_resolved_r2", "_R2")
    base_name = base_name.replace("_inline_umi_stats_resolved_r1", "_R1")
    name, sample, lane, read = base_name.split("_")
    # Load the file into a DataFrame
    dataframe = pd.read_csv(csv_file)

    dataframe["sample_name"] = name + "_" + sample
    dataframe["lane"] = lane
    dataframe["read"] = read
    # Add the DataFrame to the dictionary
    dataframes[base_name] = dataframe

# concatenate all dataframes
merged_dataframe = pd.concat(dataframes.values())
# Put sample_name, lane, and read as the first three columns
cols = ["sample_name", "lane", "read"] + [
    col
    for col in merged_dataframe.columns
    if col not in ["sample_name", "lane", "read"]
]
# save
merged_dataframe[cols].to_csv("inline_umistats_resolved_merged.csv", index=False)
