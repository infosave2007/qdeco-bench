"""Verify that README.md benchmark tables stay strictly synchronized with live code."""
from __future__ import annotations

from pathlib import Path

from qdeco_bench.cli import generate_markdown_report


def test_readme_benchmark_tables_match_live_code() -> None:
    readme_path = Path(__file__).resolve().parent.parent / "README.md"
    readme_text = readme_path.read_text(encoding="utf-8")

    begin_marker = "<!-- BEGIN:BENCHMARK_TABLES -->"
    end_marker = "<!-- END:BENCHMARK_TABLES -->"
    assert begin_marker in readme_text and end_marker in readme_text

    section = readme_text.split(begin_marker, 1)[1].split(end_marker, 1)[0].strip()
    expected = generate_markdown_report().strip()
    assert section == expected, (
        "README.md benchmark tables are out of sync with live qdeco-bench output; "
        "run `qdeco-bench report` and update the BENCHMARK_TABLES block."
    )
