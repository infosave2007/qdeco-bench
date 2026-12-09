"""CLI smoke tests for qdeco-bench."""
from __future__ import annotations

import json

from qdeco_bench.cli import main


def test_cli_json_subcommands(capsys) -> None:
    for args, top_key in (
        (["budget", "--json"], "platforms"),
        (["hardware", "--json"], "hardware"),
        (["lindblad", "--json"], "max_born_weight_drift"),
        (["chaos", "--nx", "24", "--ny", "18", "--json"], "spacing_ratios"),
        (["report", "--json"], "optomechanical_budgets"),
    ):
        rc = main(args)
        assert rc == 0
        captured = capsys.readouterr()
        payload = json.loads(captured.out)
        assert top_key in payload


def test_cli_text_report_output(capsys) -> None:
    rc = main(["report"])
    assert rc == 0
    out = capsys.readouterr().out
    assert "Vienna_Optical_SiO2_200nm_Trap" in out
    assert "Cryo_Meissner_Nb_1um_Sphere" in out
