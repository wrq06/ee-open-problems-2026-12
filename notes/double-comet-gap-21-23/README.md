# Double-comet adjacency spectral gap census (n = 21, 22, 23)

Computational census of the Jovović–Koledin–Stanić conjecture on the minimum
adjacency spectral gap of trees, for the three orders at the left end of the
open band 21 ≤ n ≤ 199 left by Cai–Chen–Zhang (arXiv:2610.02913).

**Not** a new resistance identity. See `RESULT.md` (Chinese research note).

## Run the verifier

```bash
python3 -m pip install numpy mpmath   # if needed
python3 verify.py                     # certificate + mpmath near-window + n≤16 if gentreeg found
python3 verify.py --full              # also re-enumerate n=21..23 (slow)
```

`gentreeg` (nauty): put on `PATH`, set `GENTREEG=/path/to/gentreeg`, or place at
`tools/nauty27r4/gentreeg` relative to the working directory. The verifier does
not hardcode a machine-specific absolute path.

## Layout

- `RESULT.md` — statement, prior work, numerical honesty
- `verify.py` — third-party checker
- `src/treespec.py` — sparse6 decoder, double-comet matrices, gap helpers
- `certificates/results_21_23.json` — census + near-minimizer high-precision data
