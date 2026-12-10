# Two-Minute Video Pitch Script for Unitary Foundation Microgrant

Unitary Foundation asks for a short (~2 minute) video accompanying your application. You can record your screen + microphone in QuickTime (`Cmd+Shift+5`) showing:
1. Browser tab with https://github.com/infosave2007/qdeco-bench and https://pypi.org/project/qdeco-bench/
2. Terminal running the 3 demo commands below (`pip install qdeco-bench` already works out of the box!).

---

## Terminal Commands to Run Live on Screen

```bash
qdeco-bench budget
qdeco-bench sweep --platform Ground_Meissner_Nb_1um_FreeFall_NbShield --param p_mbar --start 1e-16 --stop 1e-12 --points 5 --log
qdeco-bench export --target qutip
```

---

## English Voiceover (~260 words, ~1 min 50 sec at natural pace)

**[0:00–0:25 | Who I Am & The Problem]**
Hi, I'm Oleg Kirichenko, creator of `qdeco-bench`—and I've previously built open-source scientific tools including `cmf` in Rust and `svetoch` for optical computing.
When researchers design levitated-optomechanics experiments or benchmark noisy quantum hardware, everyone ends up writing brittle one-off scripts to estimate decoherence from residual gas, blackbody radiation, photon recoil, magnetic Johnson wall noise, and trap vibrations. Small factor errors—like mixing one-sided and two-sided PSD conventions, or thin-slab versus half-space geometry—silently change predicted dephasing rates by orders of magnitude.

**[0:25–1:00 | Live Terminal Demo (`v0.3.1` Already Live)]**
`qdeco-bench` solves this as a lightweight, MIT-licensed, quadrature-verified baseline in pure NumPy and SciPy, already live on PyPI via `pip install qdeco-bench` and archived on Zenodo.
*(Run `qdeco-bench budget`)*
With one command, it audits all five physical channels side by side—for instance showing immediately why a 200-nanometer optical tweezer is blinded by photon recoil at `4e13` Hertz, while a laserless cryogenic niobium sphere reaches an SNR above 31.
*(Run `qdeco-bench sweep ...` and `qdeco-bench export --target qutip`)*
You can sweep vacuum or geometry parameters and directly export calibrated collapse rates into `QuTiP` or `Qiskit Aer` noise models—already verified across Linux, macOS, Windows, and live QuTiP 5 CI.

**[1:00–1:35 | What the \$4,000 Microgrant Funds (`v0.4.0`)]**
Since the `v0.3.1` core is already shipped, a \$4,000 Unitary Foundation microgrant over 12 weeks funds three concrete milestones:
First, full `T1`/`T2` thermal-relaxation and Bloch–Redfield bath adapters for `QuTiP` and `Qiskit Aer`, plus an end-to-end error-mitigation benchmark using `Mitiq`.
Second, expanding our preset catalog from 8 to 20+ peer-reviewed qubit, ion, spin, and nanoparticle platforms with primary DOIs.
And third, `v0.4.0` with an MkDocs documentation site, CI-tested Jupyter tutorials, and community onboarding.

**[1:35–1:50 | Closing]**
Every formula is documented with validity bounds and verified by independent quadrature tests. Thank you for considering `qdeco-bench`!

---

## Краткая подсказка на русском (что говорить в каждом блоке)

- **0:00–0:25:** Представиться (Oleg Kirichenko, автор `cmf`, `svetoch`, `qdeco-bench`). Объяснить боль: разрозненные скрипты расчёта декогеренции в лабораториях постоянно путают размерности, 1-сторонние/2-сторонние спектры (`4x`) и геометрию стенок.
- **0:25–1:00:** Показать на экране `qdeco-bench budget`, `qdeco-bench sweep` и `qdeco-bench export --target qutip` — подчеркнуть, что `v0.3.1` уже живёт на PyPI (`pip install qdeco-bench`), архивирован на Zenodo и проходит CI на 3 ОС + живой `QuTiP 5`.
- **1:00–1:35:** На что конкретно пойдут **\$4,000 за 12 недель (`v0.4.0`)**:
  1) Полноценные `T1/T2` и Bloch–Redfield (`brmesolve`) экспортеры + сквозной пример бенчмарка с **Mitiq** (из экосистемы Unitary Foundation);
  2) Каталог `20+` опубликованных платформ (трансмоны, флюксониумы, ионы, NV-центры, нейтральные атомы, левитированные ловушки) с DOI;
  3) Сайт документации `MkDocs`, 2 авто-тестируемых Jupyter-ноутбука и онбординг сообщества.
- **1:35–1:50:** Поблагодарить команду Unitary Foundation.
