"""Tests for the structural mapper."""

from __future__ import annotations

import pytest

from prefixgen.core.cell_map import generate_base_matrix, legalize_completion
from prefixgen.core.types import CellMap, PrefixOp
from prefixgen.map.base import MappingConfig
from prefixgen.map.registry import get


@pytest.fixture
def sample_cm() -> CellMap:
    return CellMap(8, legalize_completion(generate_base_matrix(8)))


@pytest.fixture
def sample_op() -> PrefixOp:
    return PrefixOp("adder")


def test_structural_mapper(sample_cm: CellMap, sample_op: PrefixOp) -> None:
    mapper = get("structural")
    res = mapper.map(sample_cm, sample_op, MappingConfig())
    assert res.is_ok
    assert res.cell_count == sample_cm.cells
    assert res.area_um2 == float(sample_cm.cells)


def test_unknown_mapper_raises() -> None:
    with pytest.raises(KeyError):
        get("nonexistent")
