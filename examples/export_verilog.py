"""Draw one cascade matrix and export it as a Verilog adder."""

from pathlib import Path

from prefixgen.core.types import PrefixOp
from prefixgen.gen.registry import get
from prefixgen.plotting import plot_cell_map
from prefixgen.rtl.verilog import write_verilog_file

OUT = Path("out/example_topology")
result = get("truncated_bk_pruned").generate(16)[0]
cm = result.cell_map

plot_cell_map(cm, path=OUT / "matrix.png")
write_verilog_file(OUT / "adder.v", cm, PrefixOp("adder"), top_name="prefix_adder")

print(f"digest: {cm.digest}")
print(f"Topology figure and Verilog written to {OUT}")
