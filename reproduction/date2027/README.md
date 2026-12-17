# DATE 2027 reproduction

This directory checks the analysis of the DATE 2027 paper separately from the general-purpose `prefixgen` library. It uses canonical per-network area and delay records and does not repeat synthesis or place-and-route.

## Requirements and command

From the repository root, install NumPy and Matplotlib through the existing extras:

```bash
python3 -m pip install -e ".[vis]"
python3 reproduction/date2027/reproduce.py
```

The entry point also works without editable installation when run from a source checkout, provided the dependencies are installed.

The command:

1. verifies the SHA-256 and size of every canonical data file;
2. recomputes class and subclass coverage, exclusive points, hypervolume, and best area/delay/ADP;
3. runs the published sentinel checks;
4. verifies the Brent–Kung replacement and N=64/128 scalability summaries;
5. regenerates all six paper figures.

Outputs are written to `reproduction/date2027/out/`. No Yosys, ABC, OpenROAD, OpenSTA, Icarus Verilog, PDK, or GPU is required.

## Layout

- `data/`: compact per-network records and their provenance manifest.
- `scripts/`: analysis, plotting, validation, and data-export scripts.
- `out/`: generated tables and figures, ignored by Git.

`scripts/export_data.py` documents how the compact files were produced. It requires the original experimental working tree and is not needed for reproduction from the supplied gzip files.

## What this checks

The analysis is recomputed from individual area/delay records rather than from final rounded tables. The generated aggregate JSON and CSV files can therefore be compared directly with the original analysis. The figure scripts use the same front definitions, rounding, hypervolume reference points, and styling as the paper.

This level does not rerun technology mapping. A full experimental rerun requires topology matrices, specific EDA tools, PDKs, and flow configurations. PrefixGPT training is likewise separate from the analysis of its saved networks.

## Known limitations

- N=128 post-route results cover a selected rank-based subset rather than every generated network.
- Historical random GTBK points require archived matrices for a full rerun because the original salted random seeds were not retained. The archived area/delay records are sufficient for the analysis here.
- PrefixGPT N=24 ASAP7 P&R used SIMPLE_RVT_FF, whereas the other main configurations used FULL_RVT_TT. Library basenames remain in the records and source hashes are recorded in the manifest.
