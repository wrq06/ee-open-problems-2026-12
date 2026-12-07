# Resistance-spectrum determination of \(K_{3,5}\), \(K_{3,6}\) and \(K_{3,7}\)

Exact census: among connected graphs with minimum degree at least 2 and a Foster-compatible number of edges, each of \(K_{3,5}\), \(K_{3,6}\) and \(K_{3,7}\) is the unique graph with its resistance spectrum.

This is the \(n=5,6,7\) slice of Conjecture 4.1 of Liu–Pan–Jin–Li (arXiv:2512.14195). The cases \(n=8,9,10\) remain open here. See RESULT.md.

```text
python3 verify.py           # exact arithmetic + recorded --full log
python3 verify.py --full    # re-run the geng censuses (needs nauty geng; set NAUTY_GENG if needed)
```

Python 3, standard library. The optional `--full` path uses numpy for a float prefilter.
