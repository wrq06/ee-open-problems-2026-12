# Distinct pairwise resistances — minimum edges

Author: Wang, Ruiqi · XJTLU · 2026-12-07 (Asia/Shanghai)

Under the IBM Ponder This (March 2025) model (unit resistors, all terminal-pair resistances distinct, no degree-1 vertices): a general lower bound $e(n)\ge\lceil 3n/2\rceil$, and equality for $n\in\{9,10,11,12,13,14,15,16,18\}$.

The values $e(9)=14$, $e(10)=15$, $e(12)=18$, and $e(14)=21$ were already known without degree-1 vertices (OEIS A360030 / IBM). This package's new tight certificates under the no-degree-1 rule are $n=11,13,15,16,18$. See `RESULT.md`.

```bash
python3 verify.py
```
