# Five-sided multipin switch boxes of width three need exactly 32 switches

Sides and ports are labelled $0,1,2,3,4$ and $0,1,2$, respectively. The optimum is 32 switches. Its explicit upper witness and small finite lower certificate use the Fan–Liu–Wu model with no intermediate unrequested pins. The reduction to small candidate classes below is exact.

## Upper witness

On every pair containing side 0 use the identity port matching. On the six remaining pairs, in lexicographic order, use the following matchings. The three entries list destination ports for source ports $0,1,2$, from smaller side to larger side.

| Side pair | Matched destination ports |
|---|---|
| 1,2 | 0,2,1 |
| 1,3 | 0,2,1 |
| 1,4 | 0,2,1 |
| 2,3 | 1,2,0 |
| 2,4 | 1,2,0 |
| 3,4 | 0,1,2 |

Add the switches from $(3,0)$ to $(4,1)$ and from $(3,1)$ to $(4,0)$. This gives 32 switches. All 35,775 tight demand multisets admit a routing. The count includes multiplicities of equal net types, which represent distinct nets. An unsaturated demand extends to a tight demand by adding dummy singletons.

One verification program directly enumerates connected physical terminal subsets for each net pattern, then packs these connected sets disjointly. The independent Python verifier enumerates all $6^5=7,776$ choices of local slot-to-port permutations. For every net it forms the bit mask of permutations that induce a connected subgraph on just that net's selected terminals. A nonempty intersection of all masks for a demand is necessary and sufficient for a routing, since the slot-to-port maps have already enforced disjointness and each connected net has a spanning tree.

## Exhaustion of smaller boxes

The companion structural proof excludes 30-switch boxes. Alternatively, smaller boxes can be augmented to 31 if necessary. In a 31-switch hyper-universal box every pair must have a perfect matching, by the demand of three repeated two-pin nets. Nine pairs consequently have exactly three switches and a unique perfect matching. The exceptional pair, which we may label $(3,4)$, has a perfect matching plus one extra edge. Normalize the four matchings involving side 0 to identities by independent permutations of side ports. The five ordinary matchings among sides 1 through 4 cannot be identities, by a triangle demand through side 0. There are five choices for each. The exceptional pair has six choices of matching and six choices of added edge.

Each four-side restriction that omits either side 3 or side 4 must pass the triangle, quadrilateral and three-pin tests described in the companion structural analysis. On four sides at most 125 normalized candidates need to be tested: each of the three nonreference pairs is one of five nonidentity permutations. Exactly 36 pass these necessary tests. Applying both four-side restrictions shrinks the complete 31-switch search space to 9,720 candidates, including all possible universal ones.

Permute the three ordinary sides freely, the two exceptional sides freely, and the names of the three pins at the new reference side freely. Propagating the new names along its perfect matchings re-normalizes every side. This is a group of order $3!2!3!=72$ on normalized shapes. The 9,720 candidates split into 180 orbits. The certificate `31-orbit-certificate.tsv` gives the canonical representative, orbit size, and one blocking demand for each orbit. The orbit sizes sum to 9,720. The Python verifier checks that these orbits are disjoint and complete and that each listed demand empties all 7,776 slot-to-port assignments. This proves the lower bound.

To reproduce in a standard Python 3 environment, run `python certify53.py` in this folder. The program recomputes the 180-row certificate from the supplied 46 candidate blocking demands in `blockers31.txt`. Only `router.py` and `width3_core.py` are imported; no external Python packages are required. Each net in a certificate row is encoded as the bitmask of its side set. For independent discovery, regenerate the candidate list via `python width3_core.py` and `python prepare31.py`, compile `search53.cpp` with a C++17 compiler, then pass `candidates31.txt` as its first argument; a second argument additionally scans one more switch. The positive witness has been encoded independently of the C++ search parameters in the table above.

## Coverage boundary

This finite exact optimum concerns five sides with three terminals each under arbitrary multipin requests. The 2003 TCAD paper explicitly constructs the optimum four-sided width-three box with 18 switches. Work on the general two-pin problem has different feasible demands. Neither the existence of a compact four-sided box nor the witness above settles six-sided optimality.

**Subsequent four-sided work.** M.-H. Yen, H.-K. Yen and C. Yu established the four-sided width-four and width-seven optimum counts 24 and 42; their correction supersedes the early claim of 25 switches for four-sided width four. The four-sided width-three value used here is 18. [2015 paper](https://doi.org/10.1109/TCAD.2015.2408256). Fan et al. also gave an irregular-box decomposition theorem, including explicit exact three-sided multipin and four-sided rectangular two-pin examples. [2006 paper](https://doi.org/10.1109/TC.2006.55).

## A stronger bound for any number of sides

For $k\ge5$ the five-side optimum implies a lower bound of $3\binom{k}{2}+g(k)$ switches, where $g(k)=\binom{k}{2}-t_3(k)$ and $t_3(k)$ is the number of edges in a balanced complete tripartite graph. To see this, give each pair $ij$ the nonnegative integer weight $w_{ij}$ equal to its number of switches minus three. Every set of five sides has weight at least two. If the graph of zero-weight pairs contains no four-clique, Turán's theorem gives the claim. Otherwise take a zero-weight four-clique. Each external vertex has weight at least two into it. For $5\le k\le8$, $2(k-4)\ge g(k)$. For $k\ge9$ induction gives at least $g(k-4)+2(k-4)\ge g(k)$, as follows directly on writing $k$ modulo three. This is the sharp consequence of the five-side weight constraint alone: partition the sides into three balanced classes, assign one to each within-class pair and zero to all remaining pairs, and every five-set has weight at least two.

**Simple-path strengthening.** The stated optimum witness can connect every multipin net by a simple path, simultaneously across all nets. The upper-bound verifier tests each induced physical terminal set for a spanning path by trying every vertex order and checking each consecutive switch. It then intersects the per-net assignment masks across the full demand. The lower bound already applies to arbitrary connected trees, so the exact value is unchanged by the path requirement.

The displayed five-side witness has maximum terminal fanout five. A bound of four at each of its 15 terminals would permit at most 30 switches, whereas the optimum is 32. The witness minimizes both metrics simultaneously.
