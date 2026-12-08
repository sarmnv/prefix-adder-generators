"""Command-line interface for prefixgen."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Sequence

from prefixgen._version import __version__
from prefixgen.gen.registry import list_generators as list_gen
from prefixgen.map.registry import list_mappers as list_map
from prefixgen.pipeline.config import RunConfig
from prefixgen.pipeline.pipeline import Pipeline


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="prefixgen",
        description="Generate and map prefix adder Pareto fronts.",
    )
    parser.add_argument("--version", action="version", version=f"prefixgen {__version__}")
    parser.add_argument("--list-generators", action="store_true", help="list registered generators")
    parser.add_argument("--list-mappers", action="store_true", help="list registered mappers")
    parser.add_argument("--n", type=int, default=None, help="network width")
    parser.add_argument(
        "--generators",
        type=str,
        default=None,
        help="comma-separated generator names or 'complete_front'",
    )
    parser.add_argument(
        "--generator-kwargs",
        type=str,
        default=None,
        help="JSON object mapping generator names to parameter objects",
    )
    parser.add_argument("--mapper", type=str, default="structural", help="mapper name")
    parser.add_argument("--op", type=str, default="adder", help="operation name")
    parser.add_argument("--plot", type=str, default=None, help="path to save Pareto plot")
    parser.add_argument("--output-dir", type=str, default=None, help="output directory")
    parser.add_argument(
        "--library",
        type=str,
        default=None,
        help="library/tech model for analytical mapper",
    )
    parser.add_argument(
        "--pdk",
        type=str,
        default=None,
        help="PDK name for yosys/abc mappers (required unless --lib is given)",
    )
    parser.add_argument(
        "--lib",
        type=str,
        default=None,
        help="path to liberty file for yosys/abc mappers",
    )
    parser.add_argument(
        "--emit-verilog",
        action="store_true",
        help="write Verilog netlists for Pareto-front points",
    )
    parser.add_argument(
        "--with-cin",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="include carry-in port",
    )
    parser.add_argument(
        "--with-cout",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="include carry-out port",
    )
    parser.add_argument(
        "--verify",
        action="store_true",
        help="run Icarus Verilog simulation on Pareto-front points (adder only)",
    )
    parser.add_argument(
        "--timeout",
        type=float,
        default=None,
        help="per-point synthesis timeout in seconds (default: 300)",
    )
    parser.add_argument(
        "--extra",
        "-X",
        action="append",
        default=[],
        help="extra mapper key=value pairs, e.g. -X abc_script='map; topo' (repeatable)",
    )
    parser.add_argument(
        "--openroad-root",
        type=str,
        default=None,
        help="OpenROAD source tree root (required for the openroad mapper)",
    )
    parser.add_argument(
        "--openroad-flow",
        type=str,
        default=None,
        choices=["inline", "fast", "full"],
        help="OpenROAD flow variant (default: inline)",
    )
    parser.add_argument(
        "--openroad-platform",
        type=str,
        default=None,
        choices=["nangate45", "asap7"],
        help="OpenROAD platform (default: nangate45)",
    )
    parser.add_argument(
        "--synth",
        type=str,
        default=None,
        choices=["yosys", "abc", "mockturtle"],
        help="synthesizer for the openroad mapper (default: yosys)",
    )
    return parser


def _error(message: str) -> int:
    print(f"prefixgen: error: {message}", file=sys.stderr)
    return 2


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)

    if args.list_generators:
        for name in list_gen():
            print(name)
        return 0

    if args.list_mappers:
        for name in list_map():
            print(name)
        return 0

    if args.n is None:
        return _error("--n is required unless --list-generators or --list-mappers is used")

    if args.generators is None:
        return _error("--generators is required")

    generator_names = [g.strip() for g in args.generators.split(",") if g.strip()]
    if not generator_names:
        return _error("--generators must contain at least one name")

    try:
        generator_kwargs = json.loads(args.generator_kwargs) if args.generator_kwargs else {}
    except json.JSONDecodeError as exc:
        return _error(f"--generator-kwargs is not valid JSON: {exc.msg}")
    if not isinstance(generator_kwargs, dict):
        return _error("--generator-kwargs must be a JSON object")
    for name, kwargs in generator_kwargs.items():
        if name not in generator_names:
            return _error(f"--generator-kwargs references unselected generator {name!r}")
        if not isinstance(kwargs, dict):
            return _error(f"parameters for generator {name!r} must be a JSON object")

    extra: dict[str, str] = {}
    for item in args.extra:
        if "=" not in item:
            return _error(f"--extra must be key=value, got {item!r}")
        key, value = item.split("=", 1)
        extra[key] = value
    if args.library:
        extra["library"] = args.library
    if args.openroad_root:
        extra["openroad_root"] = args.openroad_root
    if args.openroad_flow:
        extra["flow_script"] = args.openroad_flow
    if args.openroad_platform:
        extra["platform"] = args.openroad_platform
    if args.synth:
        if args.mapper != "openroad":
            print(
                f"prefixgen: warning: --synth is ignored for mapper {args.mapper!r} "
                "(only openroad supports synthesizer selection)",
                file=sys.stderr,
            )
        else:
            extra["synth"] = args.synth

    config = RunConfig(
        n=args.n,
        generators=generator_names,
        mapper=args.mapper,
        op=args.op,
        output_dir=args.output_dir,
        plot=args.plot,
        emit_verilog=args.emit_verilog,
        with_cin=args.with_cin,
        with_cout=args.with_cout,
        verify=args.verify,
        generator_kwargs=generator_kwargs,
        pdk=args.pdk,
        lib=args.lib,
        timeout=args.timeout,
        extra=extra,
    )

    pipeline = Pipeline(config)
    summary = pipeline.run()

    print(f"N={summary['n']}, mapper={summary['mapper']}")
    generated = len(summary['records'])
    front_size = len(summary['front'])
    print(f"generated {generated} points, Pareto front has {front_size} points")
    print("front:")
    for point in summary["front"].points:
        print(f"  {point.generator:30s} depth={point.standard_depth:3d} cells={point.cells:4d}")

    if args.plot:
        print(f"plot saved to {args.plot}")
    if args.emit_verilog:
        rtl_dir = (Path(args.output_dir) if args.output_dir else Path("prefixgen_outputs")) / "rtl"
        print(f"verilog written to {rtl_dir}")
    if args.verify:
        verification = summary.get("verification", {})
        passed = verification.get("passed", 0)
        failed = verification.get("failed", 0)
        print(f"verification: {passed} passed, {failed} failed")

    return 0


if __name__ == "__main__":
    sys.exit(main())
