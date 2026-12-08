"""Functional verification of a mapped netlist with Icarus Verilog.

Cell models are generated from the same genlib the mapper used, so a
mismatch means a bug in the liberty->genlib converter or in the synthesis
pipeline, not in the models.
"""

from __future__ import annotations

import re
import subprocess
import tempfile
from pathlib import Path

_GATE_RE = re.compile(r"^GATE\s+(\S+)\s+([-\d.eE+]+)\s+(.*)$")
_ASSIGN_RE = re.compile(r"([A-Za-z_$][\w$]*)\s*=\s*([^;]+);")
_PIN_RE = re.compile(r"^\s*PIN\s+(\S+)")
_IDENT_RE = re.compile(r"[A-Za-z_$][\w$]*")
_KITTY_CONST_RE = re.compile(r"(?<![\w$])CONST([01])(?![\w$])")


def _kitty_to_verilog(expr: str) -> str:
    """Translate a kitty formula (from genlib) to a Verilog expression."""
    expr = expr.strip()
    expr = _KITTY_CONST_RE.sub(r"\1", expr)
    expr = expr.replace("!", "~").replace("*", "&").replace("+", "|")
    return expr


def parse_genlib_cells(genlib_path: Path) -> dict[str, dict]:
    """Return {cell_name: {"inputs": [...], "outputs": {pin: verilog_expr}}}."""
    cells: dict[str, dict] = {}
    cur: dict | None = None
    for line in Path(genlib_path).read_text().splitlines():
        m = _GATE_RE.match(line)
        if m:
            name, _, rest = m.groups()
            cur = cells.setdefault(name, {"inputs": [], "outputs": {}})
            for pin, expr in _ASSIGN_RE.findall(rest):
                cur["outputs"][pin] = _kitty_to_verilog(expr)
            continue
        if cur is None:
            continue
        p = _PIN_RE.match(line)
        if p and p.group(1) != "*":
            if p.group(1) not in cur["inputs"]:
                cur["inputs"].append(p.group(1))
    # Wildcard-PIN libraries (e.g. bundled SIMPLE_SEQ): inputs from exprs.
    for name, cur in cells.items():
        if not cur["inputs"]:
            seen: list[str] = []
            for expr in cur["outputs"].values():
                for ident in _IDENT_RE.findall(expr):
                    if ident not in seen and ident not in cur["outputs"]:
                        seen.append(ident)
            cur["inputs"] = seen
    return cells


def emit_cell_models(genlib_path: Path, used_cells: set[str]) -> str:
    """Emit behavioral Verilog models for the used cells."""
    cells = parse_genlib_cells(genlib_path)
    chunks = []
    for name in sorted(used_cells):
        if name not in cells:
            raise ValueError(f"cell {name!r} not found in {genlib_path}")
        cur = cells[name]
        ports = cur["inputs"] + list(cur["outputs"])
        decls = ""
        if cur["inputs"]:
            decls += f"  input {', '.join(cur['inputs'])};\n"
        decls += f"  output {', '.join(cur['outputs'])};\n"
        body = "\n".join(f"  assign {pin} = {expr};"
                         for pin, expr in cur["outputs"].items())
        chunks.append(
            f"module {name} ( {', '.join(ports)} );\n"
            f"{decls}"
            f"{body}\nendmodule"
        )
    return "\n\n".join(chunks) + "\n"


def emit_adder_testbench(top: str, n: int, num_random: int = 500) -> str:
    """Testbench comparing {cout, sum} against the behavioral reference a+b."""
    return f"""\
`timescale 1ns/1ps
module tb;
  reg [{n-1}:0] a;
  reg [{n-1}:0] b;
  wire [{n-1}:0] sum;
  wire cout;
  reg [{n}:0] expected;
  integer errors;
  integer i;

  {top} dut ( .a(a), .b(b), .sum(sum), .cout(cout) );

  task check;
    begin
      expected = a + b;
      if ({{cout, sum}} !== expected) begin
        errors = errors + 1;
        $display("MISMATCH a=%h b=%h got=%h exp=%h", a, b, {{cout, sum}}, expected);
      end
    end
  endtask

  initial begin
    errors = 0;
    a = 0; b = 0; #1; check;
    a = {{{n}{{1'b1}}}}; b = {{{n}{{1'b1}}}}; #1; check;
    a = {{{n}{{1'b1}}}}; b = 1; #1; check;
    a = 1; b = {{{n}{{1'b1}}}}; #1; check;
    a = {{{n}{{1'b1}}}}; b = 0; #1; check;
    for (i = 0; i < {num_random}; i = i + 1) begin
      a = $random; b = $random; #1; check;
    end
    if (errors > 0) begin
      $display("FAILED errors=%0d", errors);
      $fatal(1);
    end
    $display("PASSED");
  end
endmodule
"""


def verify_mapped_netlist(
    mapped_v: Path,
    top: str,
    n: int,
    genlib_path: Path,
    iverilog_bin: str = "iverilog",
    vvp_bin: str = "vvp",
    timeout: float = 120.0,
) -> dict:
    """Compile mapped.v with generated cell models + reference testbench.

    Returns {"passed": bool, "log": str}.
    """
    used = set(re.findall(r"^\s*([A-Za-z_$][\w$]*)\s+[\w$]+\s*\(",
                          Path(mapped_v).read_text(), re.M))
    used.discard("module")
    models = emit_cell_models(genlib_path, used)
    tb = emit_adder_testbench(top, n)
    with tempfile.TemporaryDirectory(prefix="prefixgen_verify_") as td:
        td_path = Path(td)
        models_v = td_path / "models.v"
        tb_v = td_path / "tb.v"
        sim_out = td_path / "sim.vvp"
        models_v.write_text(models)
        tb_v.write_text(tb)
        try:
            proc = subprocess.run(
                [iverilog_bin, "-o", str(sim_out), str(models_v),
                 str(mapped_v), str(tb_v)],
                capture_output=True, text=True, timeout=timeout,
            )
        except FileNotFoundError:
            return {"passed": False, "log": f"iverilog not found: {iverilog_bin}"}
        if proc.returncode != 0:
            return {"passed": False,
                    "log": f"iverilog rc={proc.returncode}: {proc.stderr.strip()}"}
        try:
            proc = subprocess.run(
                [vvp_bin, str(sim_out)],
                capture_output=True, text=True, timeout=timeout,
            )
        except FileNotFoundError:
            return {"passed": False, "log": f"vvp not found: {vvp_bin}"}
        log = (proc.stdout + proc.stderr).strip()
        return {"passed": "PASSED" in log and "MISMATCH" not in log,
                "log": log[-2000:]}
