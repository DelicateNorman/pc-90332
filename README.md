# Two-copy Gaussification above 81% · PC-90332

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributors (50% each).

[Paper](proof.pdf) · [Source](submission/proof.md) · [Log](log.md) · [Selected technical record](trace/actions.jsonl)

The vacuum-heralded 81% benchmark is not optimal for the stated Gaussian LOCC task. We attain **1681/2025** with trace distance strictly between **0.164834 and 0.164835** at the original tolerance sqrt(47/1728). This resolves the strict inequality, leaving the exact supremum open.

Retain the 50:50 splitters but tap only a fraction of each auxiliary output for the vacuum tests. After joint success, homodyne the remainder. Use the product and a comparison of the squared readings for phase feedback, then displace and average over opposite rotations. No failures are reused. Section 5 gives a finite final rotation grid as well.

## Reproduction

Run from the repository root. The rigorous inequalities (3) use Python 3.12 standard library only:

```sh
python3 -B submission/check.py
```

Endpoints in the output are integer multiples of the indicated scale. In addition to the full-space certificate this checks the grid tolerance and rules out two incorrect feedback prescriptions. The elementary interval primitives are adapted from [our PC-90334 code](https://github.com/DelicateNorman/pc-90334/blob/6e3ba8109553bc74d74d04c0c4090d4f2de63b6b/submission/check.py); the physics and certificate here are separate.

For the independent optical simulation and the original proposal checks (NumPy 2.5.5 and SciPy 1.18.1):

```sh
curl -fsSL https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/0bb166bb4312419223c05d2d06c7d1ff554c19b1/proposals/gaussian-processing-nongaussian-entanglement/verify.py -o verify.py
sha256sum verify.py
# aff45110982d664a7949354667786b7c71aef64dacaa532bbfa13c09b770250a
python3 -B verify.py
python3 -B submission/optics.py verify.py
python3 -B verify.py --check-json submission/diagnostic.json
```

Compare [calibration](calibration.txt), [quadrature and three cutoffs](optics_output.txt) and [rational checks plus JSON output](check_output.txt). Use --write after verify.py in the optics.py command to regenerate the diagnostic; roundoff and timing may differ. The JSON is a numerical normalized cutoff-9 compression. Its consistency checks do not verify the physical circuit or the full-space claim. The physical protocol never projects onto this cutoff.

To typeset with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=17.5mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

The action record contains selected timestamped commands, trial code, drafts and abbreviated tool outputs from the Codex session; unrelated and private material is excluded. It is not a full transcript. The final scripts supersede the exploratory snippets. OpenAI Codex (gpt-6.3-astra xhigh) assisted in the research, calculations, checks and writing.

## Sources

1. Q. Qian, [PC-90332 proposal and revised instance](https://github.com/OpenRSI-Foundation/physics-commons/issues/2940) and [pinned program](https://github.com/QingyunQian/OpenProblemHunter/blob/0bb166bb4312419223c05d2d06c7d1ff554c19b1/proposals/gaussian-processing-nongaussian-entanglement/verify.py).
2. D. E. Browne, J. Eisert, S. Scheel and M. B. Plenio, [Driving non-Gaussian to Gaussian states with linear optics](https://arxiv.org/abs/quant-ph/0211173), §II, Eqs. (4)–(6).
3. E. T. Campbell and J. Eisert, [Gaussification and Entanglement Distillation of Continuous-Variable Systems: A Unifying Picture](https://arxiv.org/abs/1107.1406), Gaussian measurements and postselection.
4. E. T. Campbell, M. G. Genoni and J. Eisert, [Continuous-variable entanglement distillation and non-commutative central limit theorems](https://arxiv.org/abs/1211.5483), protocol tradeoffs.
