# Two-Minute Video Pitch Script for Unitary Foundation Microgrant

Unitary Foundation asks for a short (~2 minute) video accompanying your application. You can record your screen + microphone in QuickTime (`Cmd+Shift+5`) showing:
1. Slide/README of https://github.com/infosave2007/qdeco-bench
2. Terminal running the 3 demo commands below.

---

## Terminal Commands to Run Live on Screen

```bash
qdeco-bench budget
qdeco-bench sweep --platform Ground_Meissner_Nb_1um_FreeFall_NbShield --param p_mbar --start 1e-16 --stop 1e-12 --points 5 --log
qdeco-bench export --target qutip
```

---

## English Voiceover (~260 words, ~1 min 50 sec at natural pace)

**[0:00–0:25 | The Problem]**
Hi, I'm Oleg Kirichenko, creator of `qdeco-bench`.
When researchers design levitated optomechanics experiments or benchmark noisy quantum hardware, everyone ends up writing brittle one-off scripts to estimate decoherence from residual gas, thermal blackbody radiation, photon recoil, magnetic Johnson noise, and trap vibrations. Small factor errors—like mixing one-sided and two-sided PSD conventions, or thin-slab versus half-space wall geometry—silently change predicted dephasing rates by orders of magnitude.

**[0:25–0:55 | Live Terminal Demo]**
I built `qdeco-bench` as a lightweight, MIT-licensed, quadrature-verified baseline in pure NumPy and SciPy.
*(Run `qdeco-bench budget`)*
With one command, it evaluates all five physical channels side by side—for instance showing immediately why a 200-nanometer optical tweezer is completely blinded by photon recoil at `4e13` Hertz, while a laserless cryogenic niobium sphere reaches an SNR above 31.
*(Run `qdeco-bench sweep ...` and `qdeco-bench export --target qutip`)*
You can also sweep vacuum or geometry parameters and directly export calibrated collapse rates into `QuTiP` or `Qiskit Aer` noise models.

**[0:55–1:30 | What the \$4,000 Microgrant Funds]**
Everything up to `v0.3.0` is already tested across Linux, macOS, and Windows—including live QuTiP integration in CI.
With a `\$4,000` Unitary Fund microgrant over 12 weeks, I will deliver three concrete milestones:
First, full `T1`/`T2` thermal-relaxation and bath-spectrum adapters for both QuTiP and Qiskit Aer.
Second, an expanded peer-reviewed preset catalog covering 20+ published qubit, spin, and nanoparticle platforms.
And third, a PyPI release, MkDocs tutorials, and submission to the Journal of Open Source Software.

**[1:30–1:50 | Closing]**
Every formula is documented with validity bounds and verified by automated quadrature tests. Thank you for considering `qdeco-bench`!

---

## Краткая подсказка на русском (что говорить в каждом блоке)

- **0:00–0:25:** Представиться, объяснить боль — разрозненные скрипты расчёта декогеренции в лабораториях часто путают размерности, 1-сторонние/2-сторонние спектры и геометрию стенок.
- **0:25–0:55:** Показать на экране `qdeco-bench budget`, `qdeco-bench sweep` и `qdeco-bench export --target qutip` — как за секунду виден доминирующий канал шума и готовые операторы Линдблада для `QuTiP`/`Qiskit Aer`.
- **0:55–1:30:** Что будет сделано на грант `\$4,000` за 12 недель: полноценные `T1/T2` экспортеры, каталог `20+` опубликованных экспериментальных платформ, релиз на PyPI, сайт документации и подача статьи в JOSS.
- **1:30–1:50:** Поблагодарить команду Unitary Foundation.
