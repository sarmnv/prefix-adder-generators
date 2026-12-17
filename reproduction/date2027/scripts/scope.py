"""Generator grouping used by the DATE 2027 analysis."""

from __future__ import annotations

EXCLUDED_GENERATORS = {
    "hub_net",
    "hub_net_sweep",
    "hub_chain",
    "sparse_sklansky",
    "sparse_sklansky_sweep",
    "sparse_reinforced",
    "sparse_reinforced_sweep",
    "segmented",
    "segmented_lowdelay",
    "span_bounded",
    "tail_2burst",
    "tail_jump",
}


def generator_family(name: str) -> str:
    for prefix in (
        "brent_kung",
        "truncated_bk_pruned",
        "sklansky",
        "kogge_stone",
        "knowles",
        "han_carlson",
        "ladner_fischer",
        "ripple_tree",
        "ripple",
        "c2",
        "h4",
        "we4",
        "lin_dp",
        "lin_shih_walk_c2",
        "lin_shih_walk_h4",
        "lin_shih_walk_we4",
        "lin_shih_walk",
        "lin_shih",
        "snir",
        "lyd",
        "zhu",
        "zimmermann",
        "generalized_tbk_walk",
        "gtbk_lin",
        "tail_burst",
        "tail_jump",
        "roy",
        "span_bounded",
        "segmented_lowdelay",
        "segmented",
        "sparse_sklansky_sweep",
        "sparse_sklansky",
        "sparse_reinforced_sweep",
        "sparse_reinforced",
        "hub_net",
        "hub_chain",
        "tail_2burst",
        "prefixgpt_area",
        "prefixgpt_delay",
        "prefixgpt_adp",
        "prefixgpt",
    ):
        if name.startswith(prefix):
            return prefix
    return name
