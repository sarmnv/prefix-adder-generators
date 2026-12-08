"""Tests for Verilog emission, testbench generation and simulation."""

from __future__ import annotations

import shutil

import pytest

from prefixgen.core.types import CellMap, PrefixOp
from prefixgen.gen.parametric import get_generator
from prefixgen.rtl.verilog import (
    simulate_verilog,
    write_verilog,
    write_verilog_testbench,
)


@pytest.fixture
def adder_op() -> PrefixOp:
    return PrefixOp("adder")


@pytest.fixture
def unknown_op() -> PrefixOp:
    return PrefixOp("comparator")


def _cell_map(name: str, n: int) -> CellMap:
    return get_generator(name).generate(n)[0].cell_map


def test_write_verilog_adder_contains_modules(adder_op: PrefixOp) -> None:
    cm = _cell_map("brent_kung", 8)
    verilog = write_verilog(cm, adder_op, top_name="adder")
    assert "module adder #(" in verilog
    assert "module BLACK(" in verilog
    assert "module GREY(" in verilog
    assert "input  [N-1:0] a" in verilog
    assert "input  [N-1:0] b" in verilog
    assert "output [N-1:0] sum" in verilog
    assert "output cout" in verilog


def test_write_verilog_no_cout(adder_op: PrefixOp) -> None:
    cm = _cell_map("ripple", 8)
    verilog = write_verilog(cm, adder_op, with_cout=False)
    assert "output cout" not in verilog
    assert "assign cout" not in verilog


def test_write_verilog_with_cin(adder_op: PrefixOp) -> None:
    cm = _cell_map("ripple", 8)
    verilog = write_verilog(cm, adder_op, with_cin=True)
    assert "input  cin" in verilog
    assert "assign cin_g" in verilog
    assert "assign sum[0] = p0_0 ^ cin" in verilog


def test_write_verilog_unknown_op_raises(unknown_op: PrefixOp) -> None:
    cm = _cell_map("ripple", 8)
    with pytest.raises(NotImplementedError):
        write_verilog(cm, unknown_op)


def test_write_verilog_testbench_unknown_op_raises(unknown_op: PrefixOp) -> None:
    with pytest.raises(NotImplementedError):
        write_verilog_testbench(8, unknown_op)


class TestGreyCleanup:
    """TODO #11: column-0 p wires are dead and must not be emitted."""

    @pytest.mark.parametrize("name", ["ripple", "brent_kung", "sklansky", "kogge_stone"])
    def test_no_dead_column0_p_wires(self, name: str, adder_op: PrefixOp) -> None:
        cm = _cell_map(name, 8)
        verilog = write_verilog(cm, adder_op)
        for x in range(1, 8):
            assert f"wire p{x}_0;" not in verilog
            assert f"assign p{x}_0" not in verilog

    def test_diagonal_p0_0_kept(self, adder_op: PrefixOp) -> None:
        # p0_0 feeds sum[0] and must survive the cleanup.
        cm = _cell_map("ripple", 8)
        verilog = write_verilog(cm, adder_op)
        assert "wire p0_0;" in verilog
        assert "assign sum[0] = p0_0" in verilog

    def test_inner_p_wires_kept(self, adder_op: PrefixOp) -> None:
        # BLACK cells still need their p wires for y > 0.
        cm = _cell_map("brent_kung", 8)
        verilog = write_verilog(cm, adder_op)
        assert "wire p3_2;" in verilog
        assert "wire p7_4;" in verilog

    def test_grey_cell_still_emitted(self, adder_op: PrefixOp) -> None:
        cm = _cell_map("ripple", 8)
        verilog = write_verilog(cm, adder_op)
        assert "GREY grey1_0" in verilog
        assert "GREY grey7_0" in verilog

def test_testbench_contains_basic_structure(adder_op: PrefixOp) -> None:
    tb = write_verilog_testbench(8, adder_op, num_tests=20)
    assert "module adder_tb()" in tb
    assert "localparam N = 8" in tb
    assert "adder uut" in tb
    assert "All %0d test cases passed" in tb


def test_testbench_with_cin_cout(adder_op: PrefixOp) -> None:
    tb = write_verilog_testbench(8, adder_op, with_cin=True, with_cout=True)
    assert "reg cin;" in tb
    assert "wire cout;" in tb
    assert ".cin(cin)" in tb
    assert "{cout, sum}" in tb


def test_testbench_default_with_cout_matches_dut(adder_op: PrefixOp) -> None:
    """write_verilog and write_verilog_testbench agree on with_cout default."""
    cm = _cell_map("ripple", 8)
    dut = write_verilog(cm, adder_op)
    tb = write_verilog_testbench(8, adder_op)
    assert "output cout" in dut
    assert "wire cout;" in tb
    assert ".cout(cout)" in tb


def test_testbench_uses_seeded_random(adder_op: PrefixOp) -> None:
    tb = write_verilog_testbench(8, adder_op)
    assert "integer seed;" in tb
    assert "seed = 12345;" in tb
    assert "$random(seed)" in tb


@pytest.mark.skipif(
    shutil.which("iverilog") is None or shutil.which("vvp") is None,
    reason="iverilog / vvp not available",
)
@pytest.mark.slow
@pytest.mark.parametrize("n", [8, 16])
@pytest.mark.parametrize("name", ["ripple", "brent_kung", "sklansky"])
def test_simulate_verilog_adder_passes(name: str, n: int, adder_op: PrefixOp) -> None:
    cm = _cell_map(name, n)
    result = simulate_verilog(
        cm,
        adder_op,
        top_name=f"{name}_n{n}",
        num_tests=50,
        with_cin=False,
        with_cout=True,
    )
    assert result["passed"], f"simulation failed for {name} N={n}: {result['stderr']}"


@pytest.mark.skipif(
    shutil.which("iverilog") is None or shutil.which("vvp") is None,
    reason="iverilog / vvp not available",
)
@pytest.mark.slow
def test_simulate_verilog_with_cin_cout_passes(adder_op: PrefixOp) -> None:
    cm = _cell_map("brent_kung", 8)
    result = simulate_verilog(
        cm,
        adder_op,
        top_name="bk_cin_cout",
        num_tests=50,
        with_cin=True,
        with_cout=True,
    )
    assert result["passed"], f"simulation failed: {result['stderr']}"
