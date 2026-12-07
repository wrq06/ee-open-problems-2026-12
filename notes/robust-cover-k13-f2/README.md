# Robust cyclic difference covers: exact max periods for (k,f)=(13,2)

See `RESULT.md` (Chinese).

This closes two unfinished intervals already in the repository FAILURES table; it is not a new problem family. Max even period 44; max odd period 45.

```bash
g++ -O3 -std=c++17 -o /tmp/vc src/vertex_cover.cpp
python3 verify.py          # witnesses, receipts, live v=50..53
python3 verify.py --full   # also live-rerun v=46..49
```
