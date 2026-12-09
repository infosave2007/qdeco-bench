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
        (["sweep", "--log", "--points", "3", "--json"], "rows"),
        (["export", "--target", "qutip", "--json"], "channels"),
        (["export", "--target", "qiskit", "--json"], "p_phase"),
        (["report", "--json"], "optomechanical_budgets"),
    ):
        rc = main(args)
        assert rc == 0
        captured = capsys.readouterr()
        payload = json.loads(captured.out)
        assert top_key in payload


def test_cli_text_report_and_csv_sweep(capsys) -> None:
    rc = main(["report"])
    assert rc == 0
    out = capsys.readouterr().out
    assert "Vienna_Optical_SiO2_200nm_Trap" in out
    assert "Superconducting_Fluxonium_Qubit" in out

    rc2 = main(["sweep", "--points", "3", "--csv"])
    assert rc2 == 0
    csv_out = capsys.readouterr().out
    assert "Gamma_DP_Hz,Gamma_CSL_GRW_Hz" in csv_out
