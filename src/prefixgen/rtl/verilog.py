"""Verilog emission for prefix networks.

Public API is operation-dispatching through ``write_verilog(cell_map, op)``.
Currently only ``PrefixOp(name="adder")`` is implemented.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
import textwrap
from pathlib import Path
from typing import Any

from prefixgen.core.types import CellMap, PrefixOp


def write_verilog(
    cell_map: CellMap,
    op: PrefixOp,
    top_name: str = "prefix",
    with_cin: bool = False,
    with_cout: bool = True,
) -> str:
    """Generate Verilog for ``cell_map`` according to ``op.name``.

    Currently only ``adder`` is supported.
    """
    if op.name == "adder":
        return _write_verilog_adder(cell_map, top_name, with_cin, with_cout)
    raise NotImplementedError(f"Verilog emission not implemented for op={op.name!r}")


def write_verilog_file(
    path: Path,
    cell_map: CellMap,
    op: PrefixOp,
    top_name: str = "prefix",
    with_cin: bool = False,
    with_cout: bool = True,
) -> Path:
    """Write Verilog for ``cell_map`` to ``path``."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(write_verilog(cell_map, op, top_name, with_cin, with_cout))
    return path


def _write_verilog_adder(
    cell_map: CellMap,
    top_name: str = "adder",
    with_cin: bool = False,
    with_cout: bool = True,
) -> str:
    """Generate a complete N-bit adder Verilog netlist from a prefix tree."""
    n = cell_map.n
    lines: list[str] = []

    ports = ["  input  [N-1:0] a", "  input  [N-1:0] b"]
    if with_cin:
        ports.append("  input  cin")
    ports.append("  output [N-1:0] sum")
    if with_cout:
        ports.append("  output cout")

    lines.append(f"module {top_name} #(")
    lines.append(f"  parameter N = {n}")
    lines.append(") (")
    for i, p in enumerate(ports):
        lines.append(p + ("," if i < len(ports) - 1 else ""))
    lines.append(");")
    lines.append("")

    # Input generate/propagate bits.
    lines.append("  // input generate and propagate bits")
    lines.append("  wire [N-1:0] g0;")
    lines.append("  wire [N-1:0] p0;")
    lines.append("  assign g0 = a & b;")
    lines.append("  assign p0 = a ^ b;")
    lines.append("")

    # Optional carry-in handling.
    if with_cin:
        lines.append("  // carry-in generate/propagate")
        lines.append("  wire cin_g, cin_p;")
        lines.append("  assign cin_g = (a[0] & b[0]) | ((a[0] ^ b[0]) & cin);")
        lines.append("  assign cin_p = a[0] ^ b[0];")
        lines.append("")

    # Prefix tree wires.  The p-wire of column 0 (p{x}_0, x >= 1) is never
    # consumed: BLACK cells only read p of columns y > 0, GREY cells emit no
    # p, and the sum logic reads only diagonal p{i}_{i}.  Skip it.
    lines.append("  // prefix tree wires")
    for x in range(n):
        for y in range(x + 1):
            if cell_map.data[x, y]:
                lines.append(f"  wire g{x}_{y};")
                if y > 0 or x == 0:
                    lines.append(f"  wire p{x}_{y};")
    lines.append("")

    # Connect diagonal inputs.
    lines.append("  // input generate/propagate to prefix tree diagonal")
    for i in range(n):
        if with_cin and i == 0:
            lines.append(f"  assign g{i}_{i} = cin_g;")
            lines.append(f"  assign p{i}_{i} = cin_p;")
        else:
            lines.append(f"  assign g{i}_{i} = g0[{i}];")
            lines.append(f"  assign p{i}_{i} = p0[{i}];")
    lines.append("")

    # Prefix cells.
    lines.append("  // prefix tree cells")
    for x in range(n - 1, 0, -1):
        last_y = x
        for y in range(x - 1, -1, -1):
            if cell_map.data[x, y] == 1:
                if y == 0:
                    lines.append(
                        f"  GREY grey{x}_{y}"
                        f"(g{x}_{last_y}, p{x}_{last_y},"
                        f" g{last_y - 1}_{y}, g{x}_{y});"
                    )
                else:
                    lines.append(
                        f"  BLACK black{x}_{y}"
                        f"(g{x}_{last_y}, p{x}_{last_y},"
                        f" g{last_y - 1}_{y}, p{last_y - 1}_{y},"
                        f" g{x}_{y}, p{x}_{y});"
                    )
                last_y = y
    lines.append("")

    # Sum outputs.
    lines.append("  // sum outputs")
    if with_cin:
        lines.append("  assign sum[0] = p0_0 ^ cin;")
    else:
        lines.append("  assign sum[0] = p0_0;")
    for i in range(1, n):
        lines.append(f"  assign sum[{i}] = p{i}_{i} ^ g{i - 1}_0;")
    if with_cout:
        lines.append(f"  assign cout = g{n - 1}_0;")
    lines.append("")

    lines.append("endmodule\n")

    # BLACK/GREY module definitions.
    lines.append("module BLACK(gik, pik, gkj, pkj, gij, pij);")
    lines.append("  input gik, pik, gkj, pkj;")
    lines.append("  output gij, pij;")
    lines.append("  assign pij = pik & pkj;")
    lines.append("  assign gij = gik | (pik & gkj);")
    lines.append("endmodule\n")
    lines.append("module GREY(gik, pik, gkj, gij);")
    lines.append("  input gik, pik, gkj;")
    lines.append("  output gij;")
    lines.append("  assign gij = gik | (pik & gkj);")
    lines.append("endmodule\n")

    return "\n".join(lines)


def write_verilog_testbench(
    n: int,
    op: PrefixOp,
    top_name: str = "adder",
    num_tests: int = 100,
    with_cin: bool = False,
    with_cout: bool = True,
) -> str:
    """Return a self-checking Verilog testbench for ``write_verilog`` output."""
    if op.name == "adder":
        return _write_verilog_adder_testbench(n, top_name, num_tests, with_cin, with_cout)
    raise NotImplementedError(f"testbench not implemented for op={op.name!r}")


def write_verilog_testbench_file(
    path: Path,
    n: int,
    op: PrefixOp,
    top_name: str = "adder",
    num_tests: int = 100,
    with_cin: bool = False,
    with_cout: bool = True,
) -> Path:
    """Write a self-checking testbench to ``path``."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        write_verilog_testbench(n, op, top_name, num_tests, with_cin, with_cout)
    )
    return path


def _write_verilog_adder_testbench(
    n: int,
    top_name: str = "adder",
    num_tests: int = 100,
    with_cin: bool = False,
    with_cout: bool = False,
) -> str:
    cin_decl = "  reg cin;" if with_cin else ""
    cout_decl = "  wire cout;" if with_cout else ""
    seed_decl = "  integer seed;"
    dut_ports = ".a(a), .b(b), .sum(sum)"
    if with_cin:
        dut_ports = ".cin(cin), " + dut_ports
    if with_cout:
        dut_ports += ", .cout(cout)"
    cin_init = "cin = 0;" if with_cin else ""
    seed_init = "seed = 12345;"

    case_lines = [
        "        0: begin a = 0; b = 0; end",
        "        1: begin a = {N{1'b1}}; b = 1; end",
        "        2: begin a = {N{1'b1}}; b = {N{1'b1}}; end",
        "        3: begin a = 1 << (N-1); b = 1 << (N-1); end",
    ]
    if with_cin:
        case_lines.append(
            "        4: begin a = {N{1'b1}} - 1; b = 1; cin = 1; end"
        )
    else:
        case_lines.append("        4: begin a = {N{1'b1}} - 1; b = 1; end")
    if with_cin:
        case_lines.append(
            "        default: begin a = $random(seed); b = $random(seed); cin = 0; end"
        )
    else:
        case_lines.append(
            "        default: begin a = $random(seed); b = $random(seed); end"
        )
    case_block = "\n".join(case_lines)

    expected_expr = "a + b"
    if with_cin:
        expected_expr += " + cin"
    result_expr = "{cout, sum}" if with_cout else "{1'b0, sum}"

    return textwrap.dedent(
        f"""        `timescale 1ns / 1ps

        module {top_name}_tb();

          localparam N = {n};

          reg [N-1:0] a;
          reg [N-1:0] b;
          {cin_decl}
          wire [N-1:0] sum;
          {cout_decl}
          {seed_decl}

          reg [N:0] expected;
          integer failures;
          integer i;

          {top_name} uut (
            {dut_ports}
          );

          initial begin
            a = 0;
            b = 0;
            {cin_init}
            {seed_init}
            failures = 0;
            #10;

            for (i = 0; i < {num_tests}; i = i + 1) begin
              case (i)
        {case_block}
              endcase

              expected = {expected_expr};
              #20;

              if ({result_expr} !== expected) begin
                $display("FAIL %0d: a=%h b=%h got=%h expected=%h",
                         i, a, b, {result_expr}, expected);
                failures = failures + 1;
              end
            end

            if (failures == 0)
              $display("All %0d test cases passed.", {num_tests});
            else
              $display("%0d of %0d test cases failed.", failures, {num_tests});
            $finish;
          end

        endmodule
        """
    )


def simulate_verilog(
    cell_map: CellMap,
    op: PrefixOp,
    top_name: str = "adder",
    num_tests: int = 100,
    with_cin: bool = False,
    with_cout: bool = False,
    keep_temp: bool = False,
) -> dict[str, Any]:
    """Generate Verilog + testbench and run with Icarus Verilog.

    Returns a dict with ``passed`` (bool), ``num_tests``, ``stdout`` and
    ``stderr``.  Raises RuntimeError if Icarus Verilog is not available.
    """
    if shutil.which("iverilog") is None or shutil.which("vvp") is None:
        raise RuntimeError("iverilog / vvp not available")

    tmp = tempfile.mkdtemp(prefix="prefixgen_tb_", suffix=".d")
    tmp_path = Path(tmp)
    try:
        adder_file = tmp_path / f"{top_name}.v"
        tb_file = tmp_path / f"{top_name}_tb.v"
        write_verilog_file(
            adder_file, cell_map, op, top_name, with_cin, with_cout
        )
        write_verilog_testbench_file(
            tb_file, cell_map.n, op, top_name, num_tests, with_cin, with_cout
        )

        sim_out = tmp_path / "sim"
        compile_proc = subprocess.run(
            ["iverilog", "-o", str(sim_out), str(adder_file), str(tb_file)],
            capture_output=True,
            text=True,
            timeout=120,
        )
        if compile_proc.returncode != 0:
            return {
                "passed": False,
                "num_tests": num_tests,
                "stdout": compile_proc.stdout,
                "stderr": compile_proc.stderr,
                "error": "iverilog compile failed",
            }

        run_proc = subprocess.run(
            ["vvp", str(sim_out)],
            capture_output=True,
            text=True,
            timeout=120,
        )
        passed = (
            run_proc.returncode == 0
            and "All" in run_proc.stdout
            and "passed" in run_proc.stdout
            and "FAIL" not in run_proc.stdout
        )
        return {
            "passed": passed,
            "num_tests": num_tests,
            "stdout": run_proc.stdout,
            "stderr": run_proc.stderr,
        }
    finally:
        if not keep_temp:
            shutil.rmtree(tmp_path, ignore_errors=True)
