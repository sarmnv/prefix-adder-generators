"""Tests for classical parametric generators."""

from __future__ import annotations

import pytest

from prefixgen.core.cell_map import valid_cascade
from prefixgen.gen.parametric import PARAMETRIC_GENERATORS, list_generators


@pytest.mark.parametrize("name", list_generators())
@pytest.mark.parametrize("n", [8, 16, 32])
def test_generator_produces_valid_cascade(name: str, n: int) -> None:
    gen = PARAMETRIC_GENERATORS[name]
    results = gen.generate(n)
    assert len(results) == 1
    cm = results[0].cell_map
    assert valid_cascade(cm.data)


@pytest.mark.parametrize("name", ["brent_kung", "sklansky", "kogge_stone", "ripple"])
def test_generator_depth_matches_original(name: str) -> None:
    """Regression: depths must match the original prefixgen for N=32."""
    expected = {
        "brent_kung": {"standard_depth": 8, "cells": 57},
        "sklansky": {"standard_depth": 5, "cells": 80},
        "kogge_stone": {"standard_depth": 8, "cells": 179},
        "ripple": {"standard_depth": 31, "cells": 31},
    }
    result = PARAMETRIC_GENERATORS[name].generate(32)[0]
    assert result.standard_depth == expected[name]["standard_depth"]
    assert result.cells == expected[name]["cells"]


def test_kogge_stone_is_knowles_with_full_span() -> None:
    """Kogge-Stone equals Knowles with s = n."""
    n = 16
    ks = PARAMETRIC_GENERATORS["kogge_stone"].generate(n)[0].cell_map
    knowles = PARAMETRIC_GENERATORS[f"knowles_s{n}"].generate(n)[0].cell_map
    assert ks == knowles


def test_han_carlson_max_equals_kogge_stone() -> None:
    """Han-Carlson with the largest k converges to Kogge-Stone."""
    n = 16
    hc_max = PARAMETRIC_GENERATORS["han_carlson_7"].generate(n)[0].cell_map
    ks = PARAMETRIC_GENERATORS["kogge_stone"].generate(n)[0].cell_map
    assert hc_max == ks


def test_ripple_is_zero_deficient() -> None:
    for n in [8, 16, 32]:
        cm = PARAMETRIC_GENERATORS["ripple"].generate(n)[0].cell_map
        assert cm.is_zero_deficient


def test_all_generators_are_registered_globally() -> None:
    from prefixgen.gen.registry import list_generators as global_list

    names = set(list_generators())
    global_names = set(global_list())
    assert names.issubset(global_names)
