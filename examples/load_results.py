"""Reload and optionally redraw a previously saved pipeline run."""

import argparse

from prefixgen.serialization import load_front, load_records

parser = argparse.ArgumentParser()
parser.add_argument("path", help="pipeline output directory")
parser.add_argument("--plot", help="optional output PNG or PDF for the loaded front")
args = parser.parse_args()

records = load_records(args.path)
front = load_front(args.path)

print(f"Loaded {len(records)} records and {len(front)} non-dominated topologies")
for point in front.points:
    print(point.generator, point.cell_map.digest, point.cells, point.standard_depth)

if args.plot:
    from prefixgen.plotting import plot_structural_front

    plot_structural_front(front, path=args.plot)
