# A single resistor corner tests robust monotonicity of an ideal voltage-mode R–2R DAC

## Model and result
Use N>=2 bit nodes numbered 0 (output/MSB) through N-1 (LSB). Each node connects through its own nominal 2R to an ideal zero-or-Vref bit source. Consecutive nodes connect through nominal R, and the last node connects through another nominal 2R to ground. The output has infinite input impedance. All 2N resistor values independently range within the same positive relative tolerance epsilon<1. Set R=Vref=1 and l=1-epsilon, h=1+epsilon. Strict monotonicity means positive output change for every consecutive binary code, for every allowed population. Equality at the threshold guarantees nondecrease only.

Let k=N-1 and s=ceil(N/2). At the major carry set the MSB shunt to 2h, every lower-bit shunt to 2l, the terminating resistor to 2h, the first s series resistors from the MSB to l, and the remaining k-s series resistors to h. Robust strict monotonicity holds exactly when epsilon is below the unique zero of J(epsilon)=1/(2h)-I_max(epsilon). For 0<=epsilon<=1/(2^N-1), I_max is exactly the unit lower-bit Norton current for the indicated single corner. At larger tolerances the DAC already fails a sufficient counterexample. Thus evaluating or bisecting the specified rational function on the stated bracket suffices, with O(N) work per evaluation. For heterogeneous independent resistor intervals, maximizing the Norton current for a specified carry needs at most k+1 low-then-high series patterns with lower shunts at their low endpoints and the termination high. For unequal component intervals every carry should be tested.

## Why this tests all code transitions
In a consecutive-code subtraction, some bit changes from 0 to 1, all lower bits from 1 to 0 and all higher bits have zero incremental source. The sign at the test bit and at the output agree since the higher-bit prefix is a passive chain to incremental ground and has positive transmission to the output. Clamp the test bit node to zero; the sign is that of the incremental Norton injection into it, 1/Q_bit minus the current I arriving from the tail when all lower-bit sources are +1. The rest of the circuit has positive input conductance. The carry with zero lower bits is always positive.

For identical nominal stages and uniform component ranges, the maximum I increases with tail length. Given any existing tail, replace its final terminating resistor T by a link p leading to a new shunt q at +1 and a resistor T to ground. At its old terminal of voltage x the new load draws (x-E)/Z, where E=T/(q+T), Z=p+qT/(q+T). This is strictly less than x/T for every x in [0,1]: check the endpoints and use linearity. The clamped passive subnet has an inverse-positive nodal matrix; equivalently a positive incremental injection at the last node raises the intermediate voltages and raises the current to the clamp. This makes the MSB carry worst for sign. The maximum I is continuous and nondecreasing with the nested tolerance boxes. The MSB injection 1/(2h) strictly decreases. The difference has exactly one zero because it starts positive, and by epsilon=1/(2^N-1) the following corner already has a nonpositive step: all resistors low except the MSB shunt high. Its tail has output conductance 1/(2l) and open circuit voltage 1-2^(-k), so I=(1-2^(-k))/(2l).

## Why only one change of endpoint is needed in the series links
With root clamped at zero, all lower shunts feed +1 and the termination feeds zero. The nodal comparison principle shows reducing a lower shunt resistance or increasing the terminating resistance increases I. Fix those component endpoints. For a series link j, cut it. Its two open-side boundary voltages V_L,V_R and Thevenin resistances Z_L,Z_R are independent of its resistance P_j. The current delivered from right to left is (V_R-V_L)/(Z_L+P_j+Z_R). A unit injection into the left end reaches the root with a strictly positive fraction, so I prefers the low endpoint when V_R>V_L and high when V_R<V_L. The sign is also that of the connected adjacent-node rise. Every lower shunt injects strictly positive current; by Kirchhoff the forward link currents strictly increase when oriented toward the right (or decrease in the opposite convention). Consequently the tail voltage first rises and then falls, with at most one flat link; the maximizing corner can be chosen low on the rising portion and high on the falling portion. Formally, at a box maximum, each nonflat link must have its indicated optimal endpoint. A flat link may be moved to either endpoint without changing its current or any nodal voltage. The sign convention for link currents does not affect the ordering of rising versus falling voltages.

## Which change point occurs at the monotonicity threshold
Compare the corner with its first j links low to that with its first j-1 low, subsequent links high. For the open-cut comparison write U=1-V, r=j-1 and L=k-j+1. On the left are r links l and shunts 2l, with U=1 at the root, so its open-end deficit is
U_L(r)=3*2^r/(2*4^r+1).
The interior recurrence is U_(i-1)+U_(i+1)=(5/2)U_i with far condition U_(r-1)=(3/2)U_r; the same formula gives 1 for r=0.
On the right are L shunts 2l, internal high links h, and a high terminal 2h at deficit 1. Its open-end deficit satisfies
((1-epsilon)/2)^L <= U_R(L) <= 2^(-L).
For verification, a one-stage divider ratio is exactly l/(h+l). Each further stage contributes the positive factor 2l/(2l+h+Z), where Z is the deeper equivalent resistance with sources grounded. By Rayleigh comparison with the all-low and all-high nominal ladders, l<=Z<=h. Thus each factor lies between (1-epsilon)/2 and 1/2. The upper endpoint uses h+Z>=2l.

Lowering link j is helpful when U_L(r)>=U_R(L). For j<=s, r<=L and U_L(r)>=2^(-r), establishing the claim. For j>s one has U_L(r)/2^(-L)<(3/2)*2^(L-r)<=3/4. Moreover (1-epsilon)^L >=1-L/(2^N-1)>3/4 in this range (L<=k-s and 4(k-s)<2^N-1). Thus U_L<U_R; high is optimal. Together with the one-switch form this proves the single-corner rule.

## Reproducibility
ladder.py evaluates the tail by eliminating nodes from right to left. For each pair (p,q) add the shunt current/source admittance 1/q, then divide both the Norton injection and conductance by 1+p*g. The small-order reference enumerates all resistor corners by exact fractions, including the termination. check.log gives rational enclosures for the threshold. A four-bit example at epsilon=1/16 has normalized major-carry step -59/52301, using link values (15/16,15/16,17/16), MSB/termination resistance 17/8 and other shunts 15/8. The exact 12-bit threshold is enclosed around 243.9620 ppm.

Related engineering sources: Baker, CMOS Circuit Design, Layout, and Simulation (R–2R mismatch discussion); Wei, University of Twente, section 2.4 (https://essay.utwente.nl/57985/1/scriptie_Wei.pdf); D. Levski, Worst case resistor mismatch in an R-2R ladder DAC (https://transistorized.net/litmat/Worst-Case-Resistor-Mismatch-in-an-R-2R-ladder-DAC/Worst-case-resistor-mismatch-in-an-R-2R-ladder-DAC-Deyan-Levski.pdf). The distinction is a deterministic worst-case test for the explicit independent component box. The priority of the specific endpoint pattern is unconfirmed. No claim is made concerning switches, parasitics, fabricated devices, calibrated ladders, or the model used by a commercial DAC.

## Closed transfer equation and an asymptotic design rule

Let `s=ceil(N/2)`, `k=N-1`, `m=k-s`, and put `r=(1+epsilon)/(1-epsilon)`. For N≥3 (also for N=2 with s=1), define
```
T(t) = [[1,t],[1/2,1+t/2]].
```
The threshold is the unique crossing in the proven tolerance bracket of the single equation
```
[1, 2r] T(r)^m T(1)^s [1, -1/(2r)]ᵀ = 1.
```
This gives O(log N) arithmetic evaluations by repeated squaring, including for very long ladders. Bit complexity and numerical precision are separate considerations. In particular, writing p=2^(−N), the strict monotonicity tolerance satisfies
```
epsilon_N = p − ((N−3)/3) p² + O(N² p³).
```
The coefficient of the first correction is the same for even and odd resolutions.

To derive the equation, let U_i=1−V_i on the lower ladder with the clamped root U_0=1. Write l=1−epsilon, h=1+epsilon. Let J_i be the current for the next link written in units of l and oriented as (U_next−U_i)/(p_link/l). Kirchhoff's law gives U_next=U_i+t J_i and J_next=J_i+U_next/2 for t=p_link/l, where the lower shunt is 2l. Equality of the critical Norton injections imposes J_0=−l/(2h). At the final node J_k=(1−U_k)/(2r). These are exactly the two vectors in the product.

For the expansion, set x=r−1, v₊=(1,1)ᵀ, v₋=(1,−1/2)ᵀ and w(x)=[1,2(1+x)]. The vectors v₊,v₋ have eigenvalues 2 and 1/2 for T(1). The initial state equals A v₊+(1−A)v₋ with A=x/[3(1+x)]. The effect of the upper part of the ladder is given by L=w(x)T(1+x)^m v₊/(3·2^m) and M=w(x)T(1+x)^m v₋. At x=0 they satisfy
```
L=1,  L'=(m+2)/3,     M=0,  M'=−(2/3)2^m−(1/3)2^(−m).
```
Indeed w(0)=[1,2] is a left eigenvector for 2. Differentiate each of the m matrix factors and the final row; the v₋ contribution uses the geometric sum of 4^(−j), j=0,...,m−1. The second-order remainders for L and M are O((m+1)² x²) and O(2^m(m+1)² x²), respectively, uniformly for x=O(2^(−N)). For example, in the fixed eigenbasis, the norm of T(1+x) is at most 2+C|x| and its derivative has bounded norm. Differentiating the product twice yields the bounds since m|x| is bounded.

Substitute into 1=3 A 2^k L+(1−A)2^(−s) M and use x=2epsilon/(1−epsilon). On the established threshold bracket epsilon≤1/(2^N−1), this gives
```
1 = (epsilon/p)(1+((2m+1)/3)epsilon+O(N²epsilon²))
    − (4/3)2^(m−s)epsilon + O(p epsilon + N²epsilon²).
```
First epsilon/p=1+O(Np). Substituting this estimate into the corrections yields the stated expansion since (2m+1)/3−(4/3)2^(m−s)=(N−3)/3 in either parity.
