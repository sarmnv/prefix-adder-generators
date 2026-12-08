"""Run pipeline: generate, map, build Pareto front, optionally plot."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from prefixgen.core.cell_map import (
    buffered_depth,
    cells_per_column,
    estimated_buffer_cells,
    fanout_histogram,
    max_cells_per_column,
    max_fanout,
)
from prefixgen.core.pareto import MappingMetrics, ParetoFront, ParetoPoint, RunRecord
from prefixgen.core.types import CellMap, GeneratorResult, PrefixOp
from prefixgen.gen.front import build_pareto_front
from prefixgen.gen.registry import get as get_generator
from prefixgen.map.base import MappingConfig, MappingResult
from prefixgen.map.registry import get as get_mapper
from prefixgen.pipeline.config import RunConfig
from prefixgen.plotting import plot_structural_front
from prefixgen.rtl.verilog import simulate_verilog, write_verilog_file


class Pipeline:
    """Run one generate-map-Pareto configuration end-to-end."""

    def __init__(self, config: RunConfig) -> None:
        self.config = config

    def run(self) -> dict[str, Any]:
        """Execute the pipeline and return a summary dict."""
        n = self.config.n
        op = PrefixOp(self.config.op)
        mapper = get_mapper(self.config.mapper)
        map_config = MappingConfig(
            library=self.config.lib or self.config.extra.get("library"),
            pdk=self.config.pdk,
            output_dir=self.config.output_dir,
            timeout=self.config.timeout,
            extra=self.config.extra,
        )

        results: list[GeneratorResult] = []
        records: list[RunRecord] = []

        for name in self.config.generators:
            gen = get_generator(name)
            generator_kwargs = self.config.generator_kwargs.get(name, {})
            for result in gen.generate(n, **generator_kwargs):
                cm = result.cell_map
                mapping = mapper.map(cm, op, map_config)
                record = self._make_record(result, mapping, n, op.name)
                results.append(result)
                records.append(record)

        front = build_pareto_front(results)

        # Propagate front-point aliases back to the canonical records so that
        # JSON output knows every generator that produced the same cell_map.
        aliases_by_digest: dict[str, list[str]] = {
            p.cell_map.digest: p.aliases for p in front.points
        }
        for record in records:
            if record.cell_map is not None:
                record.aliases = aliases_by_digest.get(record.cell_map.digest, [])

        summary = {
            "n": n,
            "mapper": self.config.mapper,
            "generators": self.config.generators,
            "records": records,
            "front": front,
        }

        if self.config.output_dir:
            self._save(summary)
        if self.config.plot:
            self._plot(front, self.config.plot)
        if self.config.emit_verilog:
            self._emit_verilog(front)
        if self.config.verify:
            summary["verification"] = self._verify(front)

        return summary

    def _make_record(
        self,
        result: GeneratorResult,
        mapping: MappingResult,
        n: int,
        op_name: str,
    ) -> RunRecord:
        cm = result.cell_map
        record = RunRecord.from_result(
            result,
            n=n,
            op=op_name,
            structural_metrics={
                "standard_depth": cm.standard_depth,
                "cells": cm.cells,
                "max_fanout": max_fanout(cm.data),
                "is_zero_deficient": cm.is_zero_deficient,
                "fanout_histogram": fanout_histogram(cm.data),
                "estimated_buffer_cells_2": estimated_buffer_cells(cm.data, 2),
                "buffered_depth_2": buffered_depth(cm.data, 2),
                "cells_per_column": list(cells_per_column(cm.data)),
                "max_cells_per_column": max_cells_per_column(cm.data),
            },
        )
        if mapping.is_ok:
            record.mappings[self.config.mapper] = MappingMetrics(
                mapper=mapping.mapper,
                library=mapping.library,
                area_um2=mapping.area_um2,
                delay_ps=mapping.delay_ps,
                power_mw=mapping.power_mw,
            )
        return record

    def _save(self, summary: dict[str, Any]) -> None:
        output_dir = self.config.output_dir
        assert output_dir is not None, "_save called with no output_dir"
        out = Path(output_dir)
        out.mkdir(parents=True, exist_ok=True)

        records = [self._record_to_dict(r) for r in summary["records"]]
        (out / "records.json").write_text(
            json.dumps(records, indent=2), encoding="utf-8"
        )

        front_points = [self._point_to_dict(p) for p in summary["front"].points]
        (out / "front.json").write_text(
            json.dumps(front_points, indent=2), encoding="utf-8"
        )

        meta = {
            "n": summary["n"],
            "op": self.config.op,
            "mapper": summary["mapper"],
            "generators": summary["generators"],
            "generator_kwargs": self.config.generator_kwargs,
            "front_size": len(summary["front"]),
            "total_records": len(summary["records"]),
        }
        (out / "summary.json").write_text(
            json.dumps(meta, indent=2), encoding="utf-8"
        )

    def _record_to_dict(self, record: RunRecord) -> dict[str, Any]:
        return {
            "source": record.source,
            "name": record.name,
            "params": record.params,
            "n": record.n,
            "op": record.op,
            "cell_map_hash": record.cell_map_hash,
            "cell_map": self._cell_map_to_dict(record.cell_map),
            "structural": record.structural,
            "mappings": {
                k: {
                    "mapper": m.mapper,
                    "library": m.library,
                    "area_um2": m.area_um2,
                    "delay_ps": m.delay_ps,
                    "power_mw": m.power_mw,
                }
                for k, m in record.mappings.items()
            },
            "aliases": record.aliases,
        }

    def _point_to_dict(self, point: ParetoPoint) -> dict[str, Any]:
        return {
            "generator": point.generator,
            "params": point.params,
            "cell_map_hash": point.cell_map.digest,
            "cell_map": self._cell_map_to_dict(point.cell_map),
            "standard_depth": point.standard_depth,
            "cells": point.cells,
            "is_zero_deficient": point.is_zero_deficient,
            "aliases": point.aliases,
        }

    def _cell_map_to_dict(self, cell_map: CellMap | None) -> dict[str, Any] | None:
        if cell_map is None:
            return None
        return {
            "n": cell_map.n,
            "data": cell_map.data.tolist(),
        }

    def _plot(self, front: ParetoFront, path: str) -> None:
        plot_structural_front(front, path=path)

    def _emit_verilog(self, front: ParetoFront) -> None:
        out = Path(self.config.output_dir or "prefixgen_outputs")
        rtl_dir = out / "rtl"
        op = PrefixOp(self.config.op)
        for point in front.points:
            top_name = f"{point.generator}_N{self.config.n}_d{point.standard_depth}"
            write_verilog_file(
                rtl_dir / f"{top_name}.v",
                point.cell_map,
                op,
                top_name=top_name,
                with_cin=self.config.with_cin,
                with_cout=self.config.with_cout,
            )

    def _verify(self, front: ParetoFront) -> dict[str, Any]:
        op = PrefixOp(self.config.op)
        if op.name != "adder":
            raise NotImplementedError(
                f"--verify is only supported for op=adder, got {op.name!r}"
            )

        results: dict[str, Any] = {"passed": 0, "failed": 0, "details": []}
        for point in front.points:
            top_name = f"{point.generator}_N{self.config.n}_d{point.standard_depth}"
            sim_result = simulate_verilog(
                point.cell_map,
                op,
                top_name=top_name,
                num_tests=100,
                with_cin=self.config.with_cin,
                with_cout=self.config.with_cout,
            )
            detail = {
                "generator": point.generator,
                "top": top_name,
                "passed": sim_result["passed"],
            }
            results["details"].append(detail)
            if sim_result["passed"]:
                results["passed"] += 1
            else:
                results["failed"] += 1
        return results
