"""Plotting must stay optional for structural generation."""

from __future__ import annotations

import builtins

import pytest

from prefixgen.gen.front import build_pareto_front
from prefixgen.gen.registry import get
from prefixgen.pipeline.config import RunConfig
from prefixgen.pipeline.pipeline import Pipeline
from prefixgen.plotting import plot_structural_front


def test_generation_works_when_matplotlib_is_unavailable(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    original_import = builtins.__import__

    def import_without_matplotlib(name, *args, **kwargs):
        if name.startswith("matplotlib"):
            raise ImportError("matplotlib disabled for test")
        return original_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", import_without_matplotlib)
    front = build_pareto_front(get("brent_kung").generate(8))
    with pytest.raises(RuntimeError, match=r"prefixgen\[vis\]"):
        plot_structural_front(front)

    summary = Pipeline(RunConfig(n=8, generators=["ripple", "brent_kung"])).run()
    assert len(summary["records"]) == 2
