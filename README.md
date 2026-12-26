# PC-141 · YM-C5: Sharp 4D $SU(3)$ Weak-Coupling Neutral Time Spectrum (Partial Result)

Self-contained, zero-float exact-rational-certified **partial result** for [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) block [`YM-C5`](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C5/) (*4D $SU(3)$ weak-coupling neutral time spectrum*).

> **Honest scope:** This submission does **not** prove a strictly positive lower bound $m_{\mathrm{lat}}(b) > 0$ at fixed weak coupling $b$, vacuum purity of a direct periodic limit, or any continuum limit. Block `YM-C5` remains open.

## Highlights vs. Prior Accepted `YM-C5` Work (`#4684`, `#6476`, `#7222`, `#7939`)

| Quantity | `#7222` (Sun, accepted) | **This work** | Improvement |
|---|---|---|---|
| $C_{\mathrm{plaq}}$ ($b \ge 1$ / $b \ge 21$ / $b \ge 10^6$) | `55` | **`21` / `19` / `17`** | **`2.62×`–`3.24×`** |
| All-coupling perimeter lower bound ($b > 0$) | `1/(800b)` ($b \ge 1$) | **`1/(9b+2)`** (exact $C_F/(6b)$ Casimir) | **`72.7×`–`88.9×`** |
| $C_{\mathrm{rect}}$ ($b \ge 21$ / $b \ge 10^6$) | `350,000` | **`75,000` / `32,000`** | **`4.67×` / `10.94×`** |
| Two-sided log upper $(C_1, C_2)$ ($b \ge 10^6$) | `(82,000, 6.2e10)` | **`(7,500, 2.0e8)`** | **`10.9×` / `310×`** |
| $C_D$ / $C_J$ (AM–GM thin time slab) | `26,640` / `6.13e11` | **`6,276` / `101,962`** | **`4.24×` / `6.01e6×`** |
| $\delta$ | `1 / 46,983,180` | **`1 / 6,500`** | **`7,228×`** |
| $\mathbb{CP}^2$ geodesic net ($M_+$ / $M_-$) | `691,299` | **`1,199` / `6,664`** | **`577×` / `104×`** |
| Spectral weight ($\eta_+$ / $\eta_-$) | `> 2^{-78}` | **`> 2^{-44}` / `> 2^{-48}`** | **`> 2^{34}×` / `> 2^{30}×`** |
| Band cutoff $A_{\mathrm{gen}}$ ($+$ / $-$) | `2^{116}` | **`2^{68}` / `2^{72}`** | **`2^{48}×` / `2^{44}×`** |
| Band cutoff $A_{\mathrm{dyad}}$ ($+$ / $-$) | `2^{113}` | **`2^{67}` / `2^{71}`** | **`2^{46}×` / `2^{42}×`** |
| Coupling onset $b_{*,\mathrm{gen}}$ ($+$ / $-$) | `2^{232}` | **`2^{136}` / `2^{144}`** | **`2^{96}×` / `2^{88}×`** |
| Coupling onset $b_{*,\mathrm{dyad}}$ ($+$ / $-$) | `2^{226}` | **`2^{134}` / `2^{142}`** | **`2^{92}×` / `2^{84}×`** |
| Coarse grid (dyadic / general) | `(7,6,3)R` / `(9,6,3)R` | **`(6,3,2)R` / `(8,3,2)R`** | **`3.50×` / `3.38×`** (`114×` vs `#6476`) |
| $\mathcal{C}$-dichotomy & Furry audit | — | **Theorem 3** (resolves `#7939` caveat) | New |
| Peter–Weyl $c_{(p,q)}(b) > 0$ & Stieltjes | — | **Theorem 4** | New |

## Contents

- [`proof.md`](proof.md) — Complete proofs of Theorems 1–4, comparisons, and verified citations.
- [`verify.py`](verify.py) — Zero-float pure-stdlib (`fractions.Fraction`) certificate verifier (Checks 1–13, 16/16 negative controls & tamper tests, rejects `-O`/`-OO` with exit code `2`).
- [`verify.sh`](verify.sh) — Deterministic read-only verification entry point (`< 1s` single-core).
- [`data/summary.json`](data/summary.json) — Certified constants checked against `verify.py`.
- [`check_output.txt`](check_output.txt) — Byte-identical output of `bash verify.sh`.
- [`manifest.json`](manifest.json) — SHA-256 digests of all package files (excluding itself and `check_output.txt`).
- [`log.md`](log.md) — Development and self-audit checkpoint log.
- [`trace/events.jsonl`](trace/events.jsonl) — Structured event record of derivation, audits, and verification runs.
- [`LICENSE`](LICENSE) — Apache-2.0 (code) / CC BY 4.0 (text and data).

## Reproduction

```bash
bash verify.sh
python3 -I -B verify.py --check-tamper
python3 -O -I -B verify.py   # expected: exit code 2
```

Author: Xiao Huang (Duke University, ORCID `https://orcid.org/0000-0002-8680-7029`, GitHub `xiaohuang-6`).
