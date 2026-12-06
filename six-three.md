# Six-sided multipin width-three switch boxes need precisely 49 switches

In the Fan–Liu–Wu multipin routing model, let six sides each have three terminals. The minimum number of physical switches to route all legal simultaneous requests is **49**. All net vertices belong to requested sides. Terminal identities are chosen by the router, distinct nets are vertex-disjoint and each net must induce a connected graph. The proof uses the companion five-side optimum of 32.

## Upper witness

The table lists each side-pair's physical $3\times3$ adjacency as a nine-bit integer. For a pair $i<j$, bit $3x+y$ is one when port $x$ of side $i$ connects to port $y$ of side $j$. The popcounts sum to 49.

| Side $i$ | Masks for $j=i+1,\ldots,5$ |
|---:|---|
| 0 | 273, 273, 273, 273, 275 |
| 1 | 161, 161, 161, 165 |
| 2 | 98, 98, 161 |
| 3 | 362, 161 |
| 4 | 161 |

Every one of the 2,406,208 legal multisets of nonsingleton nets routes. The listed count includes the empty request and allows empty capacity at any side. Singletons can occupy leftover ports freely. One feasibility implementation packs connected physical subsets for individual net types. A separate exhaustive implementation encodes all $6^6=46,656$ ways of assigning local demand slots to pins. For each net and its positions in those slots it computes exactly the assignments under which its induced subgraph is connected. Across distinct nets the slot maps already enforce disjointness. An intersection of their bit sets is nonempty exactly when they can route together. Its traversal adds net-side masks in nondecreasing order up to side capacity three; each legal multiset is visited once.

## Lower bound

Every side pair forces a perfect matching of three switches. In a 48-switch box the total surplus above that base is three. Deleting an arbitrary side leaves five sides and hence at least 32 switches, or two surplus units, by the five-side theorem. Consequently each side is incident with at most one surplus unit. Three such units on six sides form a perfect matching on the sides. Smaller boxes can be augmented to 48 and are thereby covered as well.

Name the three exceptional pairs $(0,5),(1,2),(3,4)$. In the restriction omitting side 5, the remaining two exceptional pairs are disjoint, each with four switches. Normalize the matchings at the ordinary root 0 to identities. On every ordinary cycle, the even-cycle alternating $1,2,\ldots$ demand requires a fixed point of transport. The odd-cycle alternating demand with singleton edges on both sides of its unsaturated vertex rules out identity transport (it would force both singletons to the same port). Exhaustively listing six interior pair matchings with one extra physical edge on each exceptional pair, subject only to these necessary cycle conditions, gives 130,896 normalized physical descriptions. The group preserving the two exceptional pairs acts by the eight possible permutations of the four endpoint sides times a simultaneous permutation of the three pins. The descriptions form 2,997 orbits. The lower certificate gives a blocking demand for 2,966 representatives. For every such demand, the verifier exhausts all $6^5$ local slot permutations and confirms that none connects all nets. There are 31 remaining representatives. Including the full group action, they give 864 allowed normalized descriptions. It suffices for this lower bound that every candidate omitted from this allowed set has a certified obstruction.

Fix one of the 31 representatives on sides 0 through 4. The four ordinary matchings incident from side 5 to sides 1–4 can be chosen in $6^3$ ways, since port labels at 5 can absorb the permutation on the pair $(1,5)$. Re-anchor the restriction on sides 1–5 at side 5 and require membership in the 864 descriptions. There are 91 compatible choices of the representative and four matchings. The pair $(0,5)$ has six choices of perfect matching and six choices of off-matching edge. For each complete candidate check the induced restriction omitting each of sides 1–4, always renormalizing using the remaining ordinary side incident with no exceptional pair. Seventy-eight descriptions pass all six local restrictions.

Every one of these 78 descriptions fails the same two-pin demand on six sides. Request two copies each of $01,23,45$ and one copy each of $03,14,25$. All six sides have three demands. The direct slot-permutation verifier confirms impossibility in all 78 boxes. This rules out 48 switches and proves the claimed optimum.

## Reproduction and prior scope

Run `python replay63.py` with Python 3 and a C++17 compiler. It reconstructs all 130,896 descriptions, checks the orbit coverage and every five-side obstruction, reconstructs all compatible gluings, tests the fixed obstruction on each one, and checks all demands on the 49-switch witness. The included certification tests differ from the connected-subset packer used in the discovery search.

Fan et al.'s 2003 paper studies the four-sided multipin problem, and Fan et al.'s 2006 irregular-box paper proves a general decomposition plus particular three-sided multipin and four-sided two-pin values. Yen et al.'s four-sided correction covers widths four and seven. The six-sided result above concerns three terminals and arbitrary multipin requests. [Fan et al., 2003](https://www.ee.cityu.edu.hk/~rcheung/papers/tcad03.pdf) · [Fan et al., 2006](https://doi.org/10.1109/TC.2006.55) · [Yen et al., 2015](https://doi.org/10.1109/TCAD.2015.2408256).

**Simple-path strengthening.** The stated optimum witness can connect every multipin net by a simple path, simultaneously across all nets. The upper-bound verifier tests each induced physical terminal set for a spanning path by trying every vertex order and checking each consecutive switch. It then intersects the per-net assignment masks across the full demand. The lower bound already applies to arbitrary connected trees, so the exact value is unchanged by the path requirement.

The displayed witness also minimizes the maximum number of physical switches at any terminal: its largest terminal degree is six. A maximum of five would permit only 45 switches on the 18 terminals, below the proved optimum of 49. The same 49-switch design therefore simultaneously attains minimum hardware count and minimum maximum terminal fanout.
