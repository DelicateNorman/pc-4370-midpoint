# PC-4370 · Exact noise thresholds for sequential quantum sign words

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each).

[Paper](proof.pdf) · [Text](submission/proof.md) · [Work log](log.md) · [Selected technical record](trace/actions.jsonl) · [Expected output](check_output.txt)

Partial solution. Three exact boundary formulas for the full heralded behavior in [3], including the Alice rank cost at half success. The general operational implication and the rest of the noisy tradeoff are open here.

Run in this directory with Python 3 (tested 3.12.3) and NumPy (tested 2.5.5), with assertions enabled:

```sh
python3 submission/word.py
python3 submission/check.py
python3 submission/answers.py
python3 submission/shells.py
```

The first evaluates the sequential Born probabilities for eight protocols and tests an intentionally incorrect reuse of an answer pair. The second tests the upper bound, decoding identities and character sums on 60 independent draws with varying success. The third checks the explicit even-dimensional pairs and the rank bounds for small k. These use floating point. The fourth checks 297 boundary and decoder cases using rational arithmetic. The proofs are analytic. No official problem checker is listed.

Rebuild the PDF with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with literature, proof, tests and writing. The timestamped selection contains technical action descriptions, public-source excerpts, working notes, draft proofs, test fragments, corrections and abbreviated outputs. It omits private and unrelated material; it is not a full transcript.

## Sources

1. [Physics Commons PC-4370](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4370), problem statement and current status.
2. R. Gallego, L. E. Würflinger, R. Chaves, A. Acín and M. Navascués, [Nonlocality in sequential correlation scenarios](https://arxiv.org/abs/1308.0477), Definitions 5–6 and Open Problem 3.
3. D. Titov, [PC-4370 #3063](https://github.com/OpenRSI-Foundation/physics-commons/issues/3063), [A sharp success exponent for sequential quantum tests of a sign word](https://github.com/DTitovAI/physics-commons-research/blob/823093760e76e8d5b3dc629a6aa2430a3a7191d9/pc-4370-quantum-word/proof.md), setup, Eqs. (1)–(3) and achievable exponent.
4. S. Tan and S. A. Jafar, [Optimal Average Success Probabilities of Binary (n, n − 1) and (n, n − 2) Quantum Random Access Codes](https://arxiv.org/abs/2607.10414), §2 and Eqs. (23)–(48), Hamming distortion and parity.
5. T. Suzuki, [Exact Rigidity of Optimal (n, n − 1) Quantum Random Access Codes](https://arxiv.org/abs/2612.05055), §§2.3, 3 and Appendix F, compression codes and pretty-good measurement bounds.
6. S. Akibue, R. Raymond, S. Tamaki and K. Teramoto, [Measurement Geometry for Quantum Random Access Codes: Beyond Nayak Bound and Toward Optimality](https://arxiv.org/abs/2606.12700), §6, in particular Theorem 4 (up to the sign convention for the second axis).
7. A. Chailloux, I. Kerenidis, S. Kundu and J. Sikora, [Optimal bounds for parity-oblivious random access codes](https://arxiv.org/abs/1404.5153), Theorem 1 and §4.1.
8. X. Zhang and Z. Cui, [PC-4369 #3280](https://github.com/OpenRSI-Foundation/physics-commons/issues/3280), [An inverse-copy separation for operational locality](https://github.com/DelicateNorman/pc-4369-feedback/blob/45f7e0283404c47f615bc596451771ec5b847501/submission/proof.md), §§2–3, Theorem 2.
9. J. Bowles, F. Baccari and A. Salavrakos, [Bounding sets of sequential quantum correlations and device-independent randomness certification](https://arxiv.org/abs/1911.11056), §§2.2, 3.1.
10. J. Kaniewski, M. Tomamichel and S. Wehner, [Entropic uncertainty from effective anti-commutators](https://arxiv.org/abs/1402.5722), background on binary measurement anticommutators.
