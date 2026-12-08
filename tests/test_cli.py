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
    ):
        rc = main(args)
        assert rc == 0
        captured = capsys.readouterr()
        payload = json.loads(captured.out)
        assert top_key in payload
