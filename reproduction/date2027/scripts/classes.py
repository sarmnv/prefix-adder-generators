"""Class tagging for the front-quality comparison.

Four classes: classical topologies, known ZD constructions, our derived
families (patterns extracted from MCTS / PrefixGPT good points), and search
(PrefixGPT). Used by the DATE metrics and figure scripts.
"""

from __future__ import annotations

from scope import generator_family

_CLASSICAL = {
    "brent_kung", "sklansky", "kogge_stone", "ripple", "ripple_tree",
}
_CLASSICAL_PREFIXES = ("knowles_", "han_carlson_", "ladner_fischer_")

_ZD_CONSTRUCTIVE = {
    "snir", "lyd", "zhu", "zimmermann", "roy",
    "c2", "h4", "we4", "lin_dp", "sheeran_parberry", "lin_shih",
}
# Walk variants of Lin-Shih implement the literature idea (we only
# reimplemented and tested them, see docs/algorithms/lin-shih-walk.md).
_ZD_PREFIXES = ("lin_shih",)

_DERIVED = {
    "tail_burst", "tail_2burst", "tail_jump",
    "generalized_tbk_walk", "gtbk_lin",
    "hub_net", "hub_chain",
    "segmented", "segmented_lowdelay",
    "sparse_sklansky", "sparse_sklansky_sweep", "sparse_reinforced",
    "truncated_bk_pruned",
    # Greedy pruning from prefixgen.core.prune, see
    # docs/algorithms/span-bounded.md — ours, not literature ZD.
    "span_bounded",
}
_DERIVED_PREFIXES = ("hub_net", "sparse_")


def class_of(generator: str) -> str:
    """Return the comparison class for a generator name."""
    if generator == "prefixgpt" or generator.startswith("prefixgpt"):
        return "search"
    if generator in _CLASSICAL or generator.startswith(_CLASSICAL_PREFIXES):
        return "classical"
    if generator in _ZD_CONSTRUCTIVE or generator.startswith(_ZD_PREFIXES):
        return "zd_constructive"
    if generator in _DERIVED or generator.startswith(_DERIVED_PREFIXES):
        return "derived"
    return "other"


CLASSES = ("classical", "zd_constructive", "derived", "search", "other")

# Honest-reward PrefixGPT runs are trained per (PDK, mapper, reward) and their
# matrices are exported with the full reward tag in the generator name:
#   prefixgpt_<pdk>_<mapper>_<reward>   e.g. prefixgpt_asap7_abc_dch_adp
# Generic (single-reward-mode) runs carry only the reward: prefixgpt_area etc.
_HONEST_SUFFIXES = tuple(
    f"{pdk}_{mapper}_{reward}"
    for pdk in ("asap7", "nangate45")
    for mapper in ("abc_map", "abc_dch", "yosys")
    for reward in ("area", "delay", "adp")
)


def is_honest(generator: str) -> bool:
    """True for per-(PDK, mapper, reward) honest-reward PrefixGPT records."""
    return any(
        generator == f"prefixgpt_{suffix}" for suffix in _HONEST_SUFFIXES
    )

# Subclass split of the derived basket: metrics can be computed per subclass
# to see which part of "ours" actually carries the front.
DERIVED_SUBCLASSES: dict[str, tuple[str, ...]] = {
    "tail": ("tail_burst", "tail_2burst", "tail_jump"),
    "gtbk": ("gtbk_lin", "generalized_tbk_walk"),
    "hub": ("hub_net", "hub_net_sweep", "hub_chain"),
    "sparse": ("sparse_sklansky", "sparse_sklansky_sweep", "sparse_reinforced"),
    "segmented": ("segmented", "segmented_lowdelay"),
    "truncated": ("truncated_bk_pruned",),
}


def subclass_of(family: str, cls: str, generator: str | None = None) -> str:
    """Subclass label from the family/generator; equals the class otherwise."""
    if cls == "search":
        if generator is not None and is_honest(generator):
            return "search/honest"
        return "search/generic"
    if cls != "derived":
        return cls
    for sub, fams in DERIVED_SUBCLASSES.items():
        if family in fams or any(family.startswith(f) for f in fams):
            return f"derived/{sub}"
    return "derived/other"


# Families plotted in the derived focus overlay.
FOCUS_DERIVED_FAMILIES = (
    "gtbk_lin", "generalized_tbk_walk", "tail_burst", "tail_2burst", "tail_jump",
)


def family_of(generator: str) -> str:
    """Stable family label (collapses aliases and parametric variants)."""
    return generator_family(generator)
