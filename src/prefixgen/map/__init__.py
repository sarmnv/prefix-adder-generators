"""Structural mapping interface."""

from prefixgen.map.base import Mapper, MappingConfig, MappingResult
from prefixgen.map.registry import get, list_mappers, register

__all__ = ["Mapper", "MappingConfig", "MappingResult", "get", "list_mappers", "register"]
