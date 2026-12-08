"""Tests for the hub-net generator."""

from __future__ import annotations

import pytest

from prefixgen.core.cell_map import valid_cascade
from prefixgen.gen.analytical.hub_chain import HubNetGenerator, HubNetSweepGenerator
from prefixgen.gen.registry import get, list_generators


@pytest.mark.parametrize("mode", ["nearest", "all", "segment"])
@pytest.mark.parametrize("n", [8, 16, 32])
def test_hub_net_default(mode: str, n: int) -> None:
    gen = HubNetGenerator(mode=mode)
    results = gen.generate(n)
    assert len(results) == 1
    cm = results[0].cell_map
    assert valid_cascade(cm.data)
    assert cm.n == n


@pytest.mark.parametrize("mode", ["nearest", "all", "segment"])
def test_hub_net_explicit_hubs(mode: str) -> None:
    n = 16
    hubs = [4, 8, 12]
    gen = HubNetGenerator(hubs=hubs, mode=mode)
    results = gen.generate(n)
    assert len(results) == 1
    cm = results[0].cell_map
    assert valid_cascade(cm.data)
    assert results[0].params["hubs"] == hubs


def test_hub_net_no_hubs() -> None:
    n = 8
    gen = HubNetGenerator(hubs=[])
    results = gen.generate(n)
    assert len(results) == 1
    cm = results[0].cell_map
    assert valid_cascade(cm.data)


def test_hub_net_unknown_mode_raises() -> None:
    with pytest.raises(ValueError):
        HubNetGenerator(mode="no_such_mode").generate(16)


def test_hub_net_sweep() -> None:
    n = 16
    gen = HubNetSweepGenerator(hub_counts=[2, 4], modes=["nearest", "segment"])
    results = gen.generate(n)
    assert results
    for r in results:
        assert valid_cascade(r.cell_map.data)


def test_hub_net_registered_globally() -> None:
    assert "hub_net" in list_generators()
    assert "hub_net_sweep" in list_generators()
    assert isinstance(get("hub_net"), HubNetGenerator)
    assert isinstance(get("hub_net_sweep"), HubNetSweepGenerator)
