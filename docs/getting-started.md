# Getting started

## Installation

```bash
python3 -m pip install -e .
```

For figures, install `prefixgen[vis]`. For development, install `prefixgen[vis,test,dev]`.

The structural workflow needs only Python and NumPy. No PDK, synthesizer, simulator, or place-and-route tool is required.

## Generate a front

```bash
prefixgen --n 16 \
  --generators ripple,brent_kung,zhu,truncated_bk_pruned,gtbk_lin \
  --mapper structural \
  --output-dir out/N16 \
  --plot out/N16/front.png
```

The combined front contains non-dominated points in `(cells, standard_depth)` coordinates. The JSON files include all generated matrices, so the results can be analysed without rerunning the generators. Use `prefixgen.serialization.load_records` and `load_front` to load them again.

Generator-specific parameters are supplied as JSON, for example `--generator-kwargs '{"zimmermann":{"depth":10}}'`.

## Choose a generator

Run `prefixgen --list-generators` and consult [the generator catalogue](generators.md). Some generators return one network, while others return a sweep or a complete structural front.

## Export and visualise

Add `--emit-verilog` to write the front points as structural Verilog. Use the scripts in `examples/` to draw per-generator fronts or a single cascade matrix.

## Optional verification

If Icarus Verilog is installed, add `--verify` to simulate each emitted adder against a behavioural reference. Verification is independent of generation and can be omitted on machines without Icarus.
