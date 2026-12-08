"""Smoke tests for the structural CLI."""

from __future__ import annotations

import json
import sys
from pathlib import Path

from prefixgen.cli.main import main


def test_list_generators(capsys: object) -> None:
    assert main(["--list-generators"]) == 0
    out = capsys.readouterr().out
    assert "brent_kung" in out
    assert "ripple" in out
    assert "gtbk_lin" in out


def test_list_mappers(capsys: object) -> None:
    assert main(["--list-mappers"]) == 0
    out = capsys.readouterr().out
    assert out.split() == ["structural"]


def test_run_structural(capsys: object) -> None:
    assert main(["--n", "8", "--generators", "brent_kung,ripple", "--mapper", "structural"]) == 0
    out = capsys.readouterr().out
    assert "brent_kung" in out
    assert "ripple" in out


def test_missing_n_errors() -> None:
    assert main(["--generators", "ripple"]) != 0


def test_missing_generators_errors() -> None:
    assert main(["--n", "8"]) != 0


def test_structural_imports_do_not_load_eda_backends() -> None:
    assert "prefixgen.map.abc" not in sys.modules
    assert "prefixgen.map.yosys" not in sys.modules
    assert "prefixgen.map.openroad" not in sys.modules
    assert "prefixgen.map.mockturtle" not in sys.modules



def test_generator_kwargs(capsys: object, tmp_path: Path) -> None:
    assert main([
        "--n", "16",
        "--generators", "zimmermann",
        "--generator-kwargs", '{"zimmermann":{"depth":10}}',
        "--output-dir", str(tmp_path),
    ]) == 0
    out = capsys.readouterr().out
    assert "depth= 10" in out
    assert "cells=  20" in out
    summary = json.loads((tmp_path / "summary.json").read_text())
    assert summary["generator_kwargs"] == {"zimmermann": {"depth": 10}}


def test_generator_kwargs_reject_invalid_input(capsys: object) -> None:
    assert main([
        "--n", "16", "--generators", "zimmermann", "--generator-kwargs", "not-json",
    ]) != 0
    assert "not valid JSON" in capsys.readouterr().err

    assert main([
        "--n", "16", "--generators", "zimmermann", "--generator-kwargs", "[]",
    ]) != 0
    assert "must be a JSON object" in capsys.readouterr().err

    assert main([
        "--n", "16", "--generators", "zimmermann",
        "--generator-kwargs", '{"ripple":{"depth":10}}',
    ]) != 0
    assert "unselected generator" in capsys.readouterr().err
