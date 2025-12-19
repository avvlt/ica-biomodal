import json

"""
This Python script is itended for use on the bin/REPORT_SPEC.JSON in 
order to 'sanitisze' the data for use in the customer-facing report.

The script follows the following rules:

1. The order of the fields within each section is preserved.
2. Sections marked as "internal" in the 'visibility' field are omitted.
3. Sections marked as "external" or "both" in the 'visibility' field are kept.
4. Fields in kept sections marked as "internal" are removed, but fields marked as 
"both" or "external" are retained.
5. All other properties of the JSON file are preserved in the output.

The script accepts two command-line arguments:
- input_file: The path to the input JSON file.
- output_file: The path to the output JSON file where the modified data will be saved.

It is likely that the output file will also be named report_spec.json, but this is 
not required. Pipelinereport will look for a file named report_spec.json 
in the container's root directory by default, so if you use a different name for 
the output file, you will need to modify the report paramater passed to pipeline 
report, and this would not allow internal values to be included.


The script reads the original JSON file, processes the sections and fields according to these rules,
and then writes the modified data to a new JSON file specified by the 'output_file' parameter.

Usage: python process_json.py input_file output_file
EXAMPLE USAGE IN singleshotseq-internal/src/package_pipeline

make_package() {
  # Define input and output file paths
  input_file="${SCRIPT_DIR}/../input.json"
  output_file="${SCRIPT_DIR}/../output.json"

  # Call the Python script with input and output file paths as parameters
  python process_json.py "$input_file" "$output_file"

  # Rest of packaging logic
  mkdir "${SCRIPT_DIR}/../biomodal-duet-${VERSION}"
  # ...
}
"""


import json
import sys

# Check for the correct number of command-line arguments
if len(sys.argv) != 3:
    print("Usage: python process_json.py input_file output_file")
    sys.exit(1)

input_file = sys.argv[1]
output_file = sys.argv[2]

# Read the original JSON file
with open(input_file, "r") as f:
    data = json.load(f)


# Define a function to filter and process sections and fields
def process_sections(sections):
    new_sections = []
    for section in sections:
        if section.get("visibility") in ["external", "both"]:
            new_fields = []
            for field in section["fields"]:
                if field.get("visibility") in ["both", "external"]:
                    new_fields.append(field)
            section["fields"] = new_fields
            new_sections.append(section)
    return new_sections


# Process the sections and fields
data["sections"] = process_sections(data["sections"])

# Write the modified data to a new JSON file
with open(output_file, "w") as f:
    json.dump(data, f, indent=4)

print(f"Processed report_spec.json written to {output_file}")
