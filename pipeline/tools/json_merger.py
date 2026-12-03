import os
import glob
import json

# === Config ===
in_dir = "/path/to/spider_opsin/10_interproscan/Morhouse_2017/json"
out_file = os.path.join(in_dir, "Morehouse_2017_combined.json")

# Collect JSON files in alphabetical order
json_files = sorted(glob.glob(os.path.join(in_dir, "output*.json")))

all_results = []
version = None

for jf in json_files:
    with open(jf, "r") as f:
        data = json.load(f)
        # capture version from first file
        if version is None and "interproscan-version" in data:
            version = data["interproscan-version"]
        # extend results
        if "results" in data:
            all_results.extend(data["results"])

# === Build combined JSON ===
combined = {
    "interproscan-version": version if version else "unknown",
    "results": all_results
}

# === Save combined JSON ===
with open(out_file, "w") as f:
    json.dump(combined, f, indent=2)

print(f"Combined {len(json_files)} files into {out_file}")
