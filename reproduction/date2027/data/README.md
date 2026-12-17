# Canonical DATE 2027 data

The gzip files contain per-network records used by the paper analysis. They are not aggregate-only tables: every record retains its matrix digest, generator, structural metrics, and area/delay values by PDK and flow.

- `front_N{16,24,32,48}.json.gz`: classical, literature ZD, derived, and retrained PrefixGPT networks.
- `constructive_N64.json.gz`: the full constructive comparison at N=64.
- `constructive_N128.json.gz`: the available constructive records, including the selected post-route subset.
- `bk_recipe.json.gz`: Brent–Kung and recipe candidates for all twelve evaluated widths.

The exporter removes full EDA logs, local absolute paths, netlist locations, and error trace details. It retains all values used by the analysis, along with library basenames and verification-related counters.

`manifest.json` records SHA-256 hashes of each source JSON and each compact gzip file. The gzip timestamp is fixed to zero so repeated exports are byte-identical.

Matrices and full EDA artifacts are not part of this analysis-level dataset. They belong to the optional full-rerun level.
