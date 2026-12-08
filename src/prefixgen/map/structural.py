"""Structural mapper: returns cell count as a proxy for area."""

from __future__ import annotations

from prefixgen.core.types import CellMap, PrefixOp
from prefixgen.map.base import Mapper, MappingConfig, MappingResult


class StructuralMapper(Mapper):
    """Mapper that uses the number of cells as the area metric."""

    @property
    def name(self) -> str:
        return "structural"

    def map(self, cell_map: CellMap, op: PrefixOp, config: MappingConfig) -> MappingResult:
        return MappingResult(
            mapper=self.name,
            area_um2=float(cell_map.cells),
            cell_count=cell_map.cells,
            standard_depth=cell_map.standard_depth,
        )
