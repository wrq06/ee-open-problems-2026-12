# A seven-sided width-three two-pin switch box needs exactly 67 switches

In the side-assigned universal switch-box model of Fan, Liu and Wu, the optimum for seven sides of three terminals each is **67**. The published counting lower bound is 63 and the 2001 seven-side construction uses 69 switches. For every odd $W\ge3$, the standard decomposition with this new three-terminal block provides a seven-sided two-pin universal box with at most $21W+4$ switches. The exact equality 67 proved here is for $W=3$.

## Wiring the optimum block

Label the seven sides $0,\ldots,6$ and the terminals at each side $0,1,2$. Connect side 0 to every other side by the identity port matching. Between any two of sides 1 through 6, connect by the matching $(0,2,1)$, except on $(1,6)$, where the matching is $(1,2,0)$. Each tuple gives destination ports for source ports 0,1,2 from the smaller to the larger side. From port 0 of sides 2,3,4,5 add one switch each to port 2 of side 6. This makes $3\binom72+4=67$ switches.

There are 52,360 maximal two-pin demands. Indeed, after padding with edges whenever two distinct sides have free capacity, six sides have degree three and the remaining side has degree zero or two. Enumerate all labelled loopless multigraphs with those degrees, allowing parallel edges. Each has a route through the stated box. Two different exact checks agree: one directly packs nine- or ten-edge sets into physical ports, and the other models each side's permutation of its three local demand slots as a six-state variable. For each requested side pair, the latter imposes a binary relation on the two local variables allowing exactly the physical switches available for every repeated demand on that pair. Arc consistency followed by exhaustive branching decides whether all these relations are simultaneously satisfiable.

## Excluding all 66-switch boxes

The demand of three parallel edges forces a perfect matching on each pair, costing 63 switches. It suffices to rule out boxes with exactly three additional switches since smaller universal boxes stay universal when augmented. Record the side pair for each additional switch, with multiplicity. The three-edge loopless multigraph on seven vertices has eight isomorphism types, each with an isolated vertex. Select a canonical representative of each type, label an isolated reference side 0, and independently permute the ports at the other six sides so that their reference matchings are identities.

An ordinary pair has no extra switch and is specified by a permutation of the ports. Every ordinary triangle must have nonidentity transport around the triangle: requesting edge multiplicities $1,2,1$ forces two distinct incident single wires at the degree-two vertex. Along the doubled pair the used singletons must correspond by transport, so identity transport forces a collision. On an ordinary four-cycle, alternately doubling two edges forces the complementary singleton to return to itself around the cycle. A completely ordinary four-cycle must therefore have transport with a fixed point.

The verifier enumerates every tuple of ordinary permutations consistent with these two necessary conditions. In particular, an ordinary nonreference pair can be given any of the five nonidentity permutations because its triangle with side 0 is ordinary. No subsequent quotient of pin labels or of the seven sides is used. The complete counts by surplus-pair pattern follow. Pair $ij$ is abbreviated $ij$ without punctuation.

| Three surplus pairs | Ordinary cores |
|---|---:|
| 56, 56, 56 | 2,313 |
| 34, 56, 56 | 3,405 |
| 46, 56, 56 | 2,211 |
| 12, 34, 56 | 4,455 |
| 23, 46, 56 | 3,405 |
| 35, 46, 56 | 2,409 |
| 36, 46, 56 | 1,695 |
| 45, 46, 56 | 3,609 |
| **Total** | **23,502** |

On a pair with $j$ surplus edges, try every $3\times3$ Boolean adjacency mask with exactly $3+j$ ones that contains a perfect matching. Undecided pairs are temporarily given all nine wires. If one of the supplied 219 legal demands fails even in this supergraph, every refinement below it is excluded. All branches of all 23,502 ordinary cores are thereby excluded. The auxiliary list of demands is only a certificate: the checking code verifies admissibility from its side loads and determines each failed routing by the same exact six-state method. In particular, completeness of this list as a census of demands is irrelevant to its use as a lower certificate.

Run `python replay73.py` with Python 3 and a C++17 compiler. It regenerates all eight three-edge surplus patterns and matching cores, checks the upper witness on all maximal demands, and replays the 219-demand lower certificate. The primary implementation used edge packing, an ordinary-core symmetry quotient, and all ordinary cycles as necessary filters. The provided replay independently uses the two weaker filters described above and a different feasibility solver.

The $(7,W)$ even-density decomposition proved by Fan, Liu and Wu splits any odd-width two-pin request into one width-three request and $(W-3)/2$ width-two requests, after padding with singletons if necessary. Each width-two component uses 42 switches, so adjoining copies to the 67-switch optimum gives $67+42(W-3)/2=21W+4$. [2001 construction and decomposition, Theorems 3–4](https://cecs.uci.edu/~papers/compendium94-03/papers/2001/aspdac01/pdffiles/8c_3.pdf). The 2007 paper resolves the exact threshold for indecomposable demands and separately bounds its general construction's approximation ratio. [TODAES 2007, Theorem 3.2 and Conclusions](https://doi.org/10.1145/1230800.1230811).


## A 68-switch construction and an analytic routing proof

Label the sides 0 through 6 and each side's ports 0,1,2. On each of the 21 side pairs connect 0 to 0, 1 to 2 and 2 to 1. Fix one special side $y$ and one omitted side $z\ne y$. From port 0 of each of the other five sides add a switch to port 1 of $y$. The total is 68.

A request is a loopless multigraph on the sides with maximum degree three. Add edges while two different sides have unused capacity. The resulting maximal graph has six sides of degree three and one distinguished side $h$ of degree zero or two, by parity. Every routing of the augmentation restricts to a routing of the original request.

If the graph induced off $h$ has a perfect matching, route its three edges on port 0. The remaining multigraph has maximum degree two. Orient every path and cycle consistently and use port 1 at the tail and port 2 at the head. All these edges are present in the unaugmented 63-switch box.

Suppose instead that no such perfect matching exists. By Tutte's theorem some set $S$ of $s$ vertices off $h$ leaves at least $s+2$ odd components off $h$ and $S$, implying $s\le2$. An odd component needs an odd positive number of edges to $S\cup\{h\}$, since its vertices all have degree three. A singleton needs three. For $s=2$, four singleton odd components need twelve outgoing edge ends, while $S\cup\{h\}$ has at most eight. For $s=1$, at least three odd components on five vertices include at least two singletons and require at least seven ends, while the complement supplies at most five. Therefore $s=0$. As $h$ has degree at most two, there are exactly two odd components, each sending one edge to $h$. A singleton would send three, so both components are triples. Writing $a$ for a triple's neighbor of $h$ and $b,c$ for its others, its internal edges must be $ab,ac,bc,bc$. These two triangles and their two bridges give the only obstruction to the 63-switch symmetric core. The two-branch obstruction and the seven-side indecomposable-demand classification are due to Fan et al.; this Tutte argument supplies a short derivation. [Earlier construction and prime classification, §3](https://www.academia.edu/10991328/On_Optimum_Designs_of_Universal_Switch_Blocks).

If the special side $y$ is the center $h$, one of the two anchors $x$ has its extra switch to $y$. Route $xh$ on this switch. Route the other bridge and a $bc$ edge in each triple on port 0. If $y$ lies in a triple, one of its two neighbors $x$ in that triple has its extra switch to $y$. Route $xy$ on it. Connect the two remaining port-0 terminals in that triple via the edge joining $y$ to the third side. Use port 0 for the bridge and a $bc$ edge of the other triple. In each case the remaining demand has maximum degree two on ports 1 and 2. At $y$ at most one residual edge remains and port 1 has already been occupied. Orient its path, if present, to assign port 2 to $y$. Orient every other path or cycle freely. This completes the proof.

For an independent finite check, compile `check68.cpp` with a C++17 compiler. Its exact terminal-disjoint edge-packing checker verifies all 52,360 maximal demands. Exactly the 630 labelled two-branch demands fail in the symmetric core, and every demand passes the 68-switch construction.

## Classification of all optima

Up to permutation of the sides and independent permutations of the three port names on each side, exactly three 67-switch topologies are universal. In each, the four surplus switches occupy four distinct interfaces all incident with the same side. For explicit representatives, use the following mask row in lexicographic order of side pairs, with each set bit $3x+y$ denoting a link from source port $x$ to destination port $y$.

```
273 273 273 273 273 273 84 84 84 84 98 84 84 84 92 84 84 92 84 B C
```

The three rows are $(B,C)=(92,92),(92,106),(106,106)$. The supplementary replay `python replay67_types.py` checks the upper property for all three representatives, computes the complete disjoint relabelling orbits, enumerates all 22 possible multigraphs of four surplus edges, and excludes every physical mask completion outside the stated orbits. There are 96 accepted normalized labelled masks across those three orbits. For a surplus incident with the reference side, its chosen perfect matching is normalized to identity, so some ordinary pairs incident with its neighbor may now be identities as well. The supplementary enumerator applies the triangle restriction only on triangles whose three pairs are ordinary.

It follows that an eight-sided width-three two-pin universal box needs at least 91 switches. Indeed, with only six surplus switches above the 84 forced by perfect matchings, deletion of any side leaves at least four surplus units, so every side has surplus degree at most two. Some side has degree two. Its deletion would leave one of the seven-side optima just classified, with a surplus star of maximum degree four, impossible in a graph of maximum degree two.

## Switch count and terminal fanout

Define switch-block flexibility $F_s$ as the largest number of physical switches incident with any one terminal. All three 67-switch optima have $F_s=10$: the three degrees at the surplus-star center are 10,6,6 in the displayed labels. A 68-switch universal box has $F_s=7$, with lexicographic pair masks

```
275 273 273 273 273 273 161 161 161 161 161 163 161 161 161 98 98 98 163 169 163
```

The same exact upper verifier tests all 52,360 maximal demands for this row. If $F_s\le6$, summing degrees over the 21 terminals gives at most 63 switches, fewer than 67. Thus the complete Pareto frontier for minimizing the pair (physical switches, maximum terminal fanout) is $(67,10)$ and $(68,7)$. The earlier seven-sided construction paired 69 switches with flexibility 7. [Fan et al., Theorem 3.1](https://www.academia.edu/10991328/On_Optimum_Designs_of_Universal_Switch_Blocks).

The classification also constrains larger boxes. In any width-three two-pin universal box on $k\ge7$ sides let $h=F_s-(k-1)$ be the allowed additional switches at one physical terminal beyond one mandatory match per other side. Every seven-side restriction has width-three fanout at most $6+h$, since each discarded side accounts for at least one incident matching edge at each retained terminal. If $h\le3$, all seven-side restrictions therefore use at least 68 switches. Double counting their surplus yields at least $5\binom{k}{2}/21$ switches above the base. Summing the extra terminal degrees gives at most $3kh/2$ surplus switches overall. Hence $h\ge\lceil5(k-1)/63\rceil$ whenever $h\le3$. In particular $F_s\ge k+1$ for every $k\ge14$ at width three. Without the fanout hypothesis the exact seven-side bound gives $h\ge\lceil4(k-1)/63\rceil$ for all $k\ge7$.
