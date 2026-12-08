"""Generate several structural families and print their metrics."""

from prefixgen.gen.registry import get

N = 16
NAMES = ("ripple", "brent_kung", "zhu", "truncated_bk_pruned", "gtbk_lin")

for name in NAMES:
    results = get(name).generate(N)
    print(f"{name}: {len(results)} network(s)")
    for result in results[:5]:
        cm = result.cell_map
        print(
            f"  digest={cm.digest[:12]} cells={cm.cells} "
            f"depth={cm.standard_depth} ZD={cm.standard_is_zero_deficient}"
        )
    if len(results) > 5:
        print(f"  ... {len(results) - 5} more")
