# Ecosystem Submissions Checklist (`PyPI`, `QOSF`, `Unitary Foundation Discord`, `JOSS`)

## 1. Publish to PyPI (`pip install qdeco-bench`)

Create an API token at https://pypi.org/manage/account/token/, then run from `/Users/oleg/dev/qdeco-bench`:

```bash
python3 -m pip install --upgrade build twine
rm -rf dist/
python3 -m build
python3 -m twine check dist/*
python3 -m twine upload dist/*
```

Once live, verify in a fresh shell:
```bash
pip install qdeco-bench
qdeco-bench report
```

---

## 2. Add to QOSF `awesome-quantum-software`

1. Fork https://github.com/qosf/awesome-quantum-software and add this alphabetical entry under **Open Quantum Systems / Simulators & Noise** (or **Benchmarks & Utilities**):

```markdown
- [qdeco-bench](https://github.com/infosave2007/qdeco-bench) - Five-channel physical decoherence budget auditor, exact CPTP Lindblad/Fokker-Planck benchmarks, 2D quantum chaos diagnostics, and noise-model exporters for QuTiP and Qiskit Aer.
```

2. Open a Pull Request citing MIT license, active GitHub Actions CI (`Linux`/`macOS`/`Windows` + `QuTiP`), and `docs/MODELS.md`.

---

## 3. Unitary Foundation Microgrant Application (`\$4,000`)

- Portal: https://unitary.foundation (Microgrants section)
- Copy proposal text from [`docs/UNITARY_FUND_PROPOSAL.md`](UNITARY_FUND_PROPOSAL.md) (after completing the two `[FILL IN]` lines).
- Attach a 2-minute video following [`docs/VIDEO_PITCH_SCRIPT.md`](VIDEO_PITCH_SCRIPT.md).

---

## 4. Journal of Open Source Software (JOSS) Submission

Ready-to-edit manuscript and BibTeX live in [`paper/paper.md`](../paper/paper.md) and [`paper/paper.bib`](../paper/paper.bib).
Recommended checklist before submitting at https://joss.theoj.org:
1. Publish package on PyPI (`v0.3.0+`) and deploy MkDocs documentation site.
2. Add at least 2 end-to-end Jupyter notebooks under `docs/tutorials/`.
3. Verify `paper/paper.md` word count (~500–1000 words) and submit via the JOSS web portal.
