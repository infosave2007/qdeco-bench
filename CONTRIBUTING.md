# Contributing to `qdeco-bench`

Contributions are welcome, especially:
- Additional published experimental optomechanical or qubit noise presets with literature citations
- Adapter integrations (`QuTiP`, `Qiskit Aer`)
- Independent numerical cross-checks of decoherence channels

## Development Setup

```bash
git clone https://github.com/infosave2007/qdeco-bench.git
cd qdeco-bench
pip install -e ".[dev]"
pytest -v
```

## Guidelines
- Every physics model addition should include exact SI unit derivation in `docs/MODELS.md`, negative controls (`param=0 -> 0`), and validation against an independent quadrature or analytic limit.
- If a change alters benchmark outputs, update `README.md` using:
  ```bash
  qdeco-bench report
  ```
  (`tests/test_docs_sync.py` enforces exact synchronization between live calculations and `README.md`).
