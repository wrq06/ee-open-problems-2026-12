# Prescribing every stability window of a minimum-phase SISO feedback loop

## The inverse problem

Fix an integer $r\ge2$ and arbitrary positive gains $k_1<\cdots<k_{2r-2}$. There is a strictly proper, relative-degree-one SISO plant $B(s)/P(s)$ of McMillan degree $n=2r-1$, with strictly Hurwitz numerator and denominator, whose stabilizing positive gains under unity negative feedback are exactly
$$
 (0,k_1)\;\cup\;(k_2,k_3)\;\cup\;\cdots\;\cup\;(k_{2r-2},\infty).
$$
Every intervening open interval has exactly two open-right-half-plane closed-loop poles. At each prescribed endpoint one simple conjugate pair is on the imaginary axis and all other poles are strictly in the left half-plane. Both $P$ and $B$ have positive coefficients. If the endpoints are rational, both polynomials may be chosen with integer coefficients. For $r=1$, take $P=s+1,B=1$.

Bu, Mesbahi and Mesbahi give a general upper bound of $\lceil n/2\rceil$ connected components of stabilizing real gains. Intersecting intervals with the positive half-line cannot increase their number. Thus $2r-1$ is the smallest possible plant order.

## 1. Construct a real plant

Write polynomials in the form $P(i\sqrt{x})=P_e(x)+i\sqrt{x}P_o(x)$ and likewise for $B$. Set $d=r-1$, $\alpha_i=2i-1$ and $\beta_i=2i$. Start with the odd parts
$$
 P_o(x)=\prod_{i=1}^d(\alpha_i-x),\qquad
 B_o(x)=\prod_{i=1}^{d-1}(\beta_i-x).
$$
A constant empty product is one. The roots satisfy $\alpha_1<\beta_1<\alpha_2<\cdots<\beta_{d-1}<\alpha_d$. The rational function $F=-P_o/B_o$ has positive derivative off its poles. Indeed it has the expansion $x+b-\sum_i w_i/(x-\beta_i)$ with all $w_i>0$, by the alternating signs of $P_o(\beta_i)$ and $B_o'(\beta_i)$ and the leading coefficients. Its restriction to the interval to the right of its last pole maps onto the real line and $F(\alpha_d)=0$. For $d=1$, $F=x-\alpha_1$. Find the unique $x_j>\alpha_d$ such that $F(x_j)=k_j$ and put
$$
 D(x)=\prod_{j=1}^{2d}(x-x_j).
$$
Define the even parts by the Bézout equation
$$
             P_o B_e-P_e B_o=D,\qquad \deg B_e,\deg P_e\le d. \tag{1}
$$
For existence, interpolate a polynomial $E$ of degree at most $d-1$ taking the values $-D(\alpha_i)/B_o(\alpha_i)$ at $\alpha_i$. Then $H=(D+E B_o)/P_o$ is a polynomial of degree $d$ with leading coefficient $(-1)^d$. Take $P_e=E+\lambda P_o,\ B_e=H+\lambda B_o$. Choose $\lambda>0$ sufficiently large to make $P_e(0)$ and $B_e(0)$ positive. This preserves (1) and the leading term of $B_e$. The formulas specify $P,B$ using univariate real root isolation and interpolation.

## 2. Check every gain

Let $O_k=P_o+kB_o$ and $E_k=P_e+kB_e$. For every $k\ge0$, $O_k$ has a unique root $\xi_i(k)$ in $[\alpha_i,\beta_i)$ for $1\le i<d$, and its last root $\xi_d(k)\ge\alpha_d$ is on the unbounded branch of $F$. All are simple and strictly increasing as functions of $k$. This follows by monotonicity and the endpoint ranges of $F$ on the corresponding pole intervals. In particular, $\xi_d(k_j)=x_j$, and the other roots are below every $x_j$.

At these roots (1) gives
$$
 E_k(\xi_i)=-D(\xi_i)/B_o(\xi_i).
$$
The sign of $B_o(\xi_i)$ is $(-1)^{i-1}$. For $i<d$, the sign of $E_k(\xi_i)$ is therefore $(-1)^i$. At the last root it is $(-1)^d$ times the sign of $D(\xi_d)$. Also $E_k(0)>0$. If $D(\xi_d)>0$, the signs force precisely $d$ positive simple zeros of $E_k$, strictly alternating as
$$
 0<e_1<\xi_1<e_2<\xi_2<\cdots<e_d<\xi_d .
$$
Since $O_k(0)>0$, the real-polynomial Hermite–Biehler criterion makes $P+kB$ strictly Hurwitz. If $D(\xi_d)<0$, the necessary alternating sign at the final odd-part zero fails, so $P+kB$ is unstable. The only possible nonzero imaginary-axis crossings are at the $x_j$, by (1). A zero root is excluded by $E_k(0)>0$ and the pencil always has degree $2d+1$. At each prescribed boundary the vanishing common even/odd factor $x-x_j$ occurs simply in $O_k$; a repeated root of $P+kB$ at $i\sqrt{x_j}$ would force multiplicity at least two in both even and odd parts. A second distinct conjugate pair at the same gain is impossible because all $x_j$ correspond to distinct gains. Continuity from the neighboring stable interval places all remaining roots strictly on the left. Thus exactly two poles are on the right when $D(\xi_d)<0$.

At $k=0$ this proves strict stability of $P$. To see that $B$ is strictly Hurwitz, note that $B_e(\beta_i)=D(\beta_i)/P_o(\beta_i)$ has sign $(-1)^i$. With $B_e(0)>0$ and leading sign $(-1)^d$, its $d$ positive simple zeros strictly interlace the $d-1$ zeros of $B_o$, with the even part supplying both extreme zeros. For $d=1$, the two endpoint signs give the single positive zero of $B_e$. The even-degree Hermite–Biehler test applies. The reconstructed $P,B$ have positive leading coefficients and therefore all their coefficients are positive. A common nonconstant real factor $G(s)$ of $P,B$ would imply a factor $G(i\sqrt{x})G(-i\sqrt{x})$ of $D$. Such a factor has no positive real zero since $P$ is strictly Hurwitz, whereas $D$ has only positive simple zeros. Hence the plant has no cancellations.

## 3. Exact integer realization for rational gains

Only the odd-part interpolation needs a rationalization step. At the real $x_j$ constructed above, the $2d$ equations
$$
 \widehat P_o(x_j)+k_j\widehat B_o(x_j)=0,
 \quad \deg\widehat P_o\le d,\quad\deg\widehat B_o\le d-1
$$
have the one-dimensional solution space spanned by $(P_o,B_o)$. Indeed, the cross product with $(P_o,B_o)$ vanishes at $2d$ points and has degree at most $2d-1$. Coprimality and $\deg P_o=d$ force a constant multiple. Fix the leading coefficient of $\widehat P_o$ to $(-1)^d$. The ensuing square system is nonsingular.

Approximate the $x_j$ by distinct positive rational values $w_j$ sufficiently closely. The normalized interpolation system stays nonsingular and gives rational odd parts tending to their real originals when $k_j$ are rational. Strict positive interlacing, each $w_j$ beyond their last zeros, and both leading signs persist. The roots of the odd parts can now be arbitrary interlacing positive numbers; the preceding monotonicity proof uses only this order and the positive slope at infinity. Then each $w_j$ lies on the final branch and corresponds to its original gain exactly. Set $D=\prod_j(x-w_j)$; obtain $E$ by the rational polynomial congruence $E B_o\equiv-D\pmod{P_o}$, $\deg E<d$. All operations are rational, and a sufficiently large integer $\lambda$ completes the construction. Clear denominators of $P,B$ jointly. The approximation can be performed with increasing rational precision until the strict root-order tests pass, giving a terminating synthesis procedure. The standard-library implementation [gain_synthesis.py](gain_synthesis.py) accepts rational gain endpoints, prints integer coefficients, and verifies its output exactly. For example, run `python gain_synthesis.py 1/10 1 5/2 9/2 6 7` to build a seventh-order plant with four prescribed stable intervals.

## 4. A five-state integer example

For desired endpoints $1,2,3,4$, one exact realization is
$$
 \begin{aligned}
 P(s)&=15s^5+130s^4+75s^3+470s^2+54s+108,\\
 B(s)&=15s^4+18s^3+321s^2+72s+894 .
 \end{aligned}
$$
Its crossing polynomial and fourth Hurwitz determinant factor as
$$
 P_o B_e-P_e B_o=225(x-2)(x-3)(x-5)(x-6),\qquad
 \Delta_4(P+kB)=729000(k-1)(k-2)(k-3)(k-4).
$$
The crossing gains in increasing order have squared frequencies $2,3,5,6$, respectively. The exact certificate verifies that the numerator and denominator are strictly Hurwitz, that the complementary intervals have right-half-plane counts $0,2,0,2,0$, and that the remaining cubic factor at each endpoint is strictly Hurwitz. See [gain_certificate.py](gain_certificate.py).

![Closed-loop stability under prescribed positive feedback gains](gain-windows.png)

## 5. Prescribe the complete real stabilizing-gain set

The construction also prescribes its leftmost endpoint. In continuous time take arbitrary $2r-1$ finite real numbers $g_0<\cdots<g_{2r-2}$. There exists a minimum-phase, strictly proper plant of order $2r-1$ with complete stabilizing-gain set
$$
 (g_0,g_1)\cup(g_2,g_3)\cup\cdots\cup(g_{2r-2},\infty).
$$
The left exterior interval has one strictly positive real pole and all others on the left. Each interior unstable interval has exactly two right-half-plane poles. In discrete time any $2r$ real numbers $g_0<\cdots<g_{2r-1}$ can likewise be the complete boundary, with stability set
$$
 (g_0,g_1)\cup(g_2,g_3)\cup\cdots\cup(g_{2r-2},g_{2r-1}).
$$
Each exterior interval has one unstable pole outside the unit circle, and each interior unstable interval has two. The discrete plant is also strictly proper, relative degree one and minimum-phase. In both settings the plant is stable precisely when $0$ belongs to the specified set, and both coefficient lists may be integral for rational endpoints. The state dimension is smallest possible in both settings, by the continuous- and discrete-time upper bounds in Bu, Mesbahi and Mesbahi.

**Continuous construction.** Translate the gains by a point in the first stable interval so that $g_0<0<g_1$. After construction one returns to the original gain coordinate by replacing $P$ by $P-tB$, where $t$ was the translation point. Choose $t$ rational for rational data. Multiply the initial $P_o$ in Section 1 by a positive constant large enough that $P_o(0)+g_0 B_o(0)>0$. This preserves alternation and the positive slope of $F$. In Section 3 normalize the leading coefficient to this new value, choosing the scaling rational when rational data are desired; the inequality at zero persists under sufficiently close approximation. Use the positive targets $g_1,\ldots,g_{2r-2}$ as before. Now choose the unique real $\lambda$ making $P_e(0)+g_0 B_e(0)=0$. Its linear coefficient $P_o(0)+g_0 B_o(0)$ is strictly positive, and (1) gives
$$
 B_e(0)=D(0)/(P_o(0)+g_0 B_o(0))>0,\qquad P_e(0)=-g_0B_e(0)>0 .
$$
Thus all previous sign proofs apply. The crossing polynomial has no spare root for any nonzero imaginary-axis crossing at any negative gain. At $g_0$ there is one simple zero pole, as the linear coefficient is $P_o(0)+g_0 B_o(0)>0$. Below $g_0$ the constant term becomes negative and the degree and positive leading coefficient persist. A positive real root then exists; it is the sole right-half-plane root by continuity from the crossing, and consequently simple. Coprimality is preserved by translating the gain. When $r=1$ just take $P=s-g_0,\ B=1$.

**Discrete construction.** Again translate to $g_0<0<g_1$ and put $K=g_{2r-1}$. For all $j<2r-1$ set $u_j=g_j/(1-g_j/K)$. These are strictly increasing and $-K<u_0<0$. Construct a continuous plant $B/P$ for the complete real boundary $u_0,\ldots,u_{2r-2}$ by the preceding argument. The polynomial $P-KB$ has exactly one positive root $a$, simple, and all its other zeros strictly on the left, since $-K<u_0$. Use the Cayley change
$$
 s=a\frac{z-1}{z+1},\qquad
 G_d(z)=\frac{B(s)}{P(s)}-\frac{1}{K}.
$$
The left half-plane maps to the open unit disk. The only positive root $a$ of $P-KB$ maps to infinity, leaving $G_d$ strictly proper with relative degree one and all its finite zeros in the disk. The poles are the transforms of the roots of $P$; there is no cancellation. For every real gain $k<K$, the closed-loop denominator, before the change of variable, is a nonzero multiple of $P+uB$ with $u=k/(1-k/K)$. This map takes $(-\infty,K)$ increasingly onto $(-K,\infty)$ and reproduces the full list of boundaries except $K$. At $K$ the characteristic polynomial, transformed to fixed degree $2r-1$, has a simple root at $z=-1$ and the transformed roots of the strictly Hurwitz $B$. For $k>K$ one has $u<-K<u_0$. The unique positive continuous-time root of the corresponding pencil lies above $a$: at $s=a$ its unnormalized value $(1-k/K)P(a)+kB(a)=P(a)>0$, while its leading coefficient is negative. It maps to a unique root $z<-1$ and the others lie in the disk. At the lower endpoint $g_0$ the crossing is at $z=1$.

For rational endpoints the continuous construction gives rational $P_e,P_o,B_e,B_o$. Multiply both odd parts by the same $\tau>0$; this preserves the odd-part zeros and the crossing gains, multiplies $D$ by $\tau$, and leaves the zero-frequency boundary and all preceding sign arguments unchanged. Replace $a$ by a nearby positive rational $a'$, choosing
$$
 \tau=-\frac{P_e(-a'^2)-K B_e(-a'^2)}
 {a'[P_o(-a'^2)-K B_o(-a'^2)]}.
$$
The denominator is nonzero at $a$: otherwise both even and odd differences vanish at $-a^2$, contradicting $D(-a^2)>0$. Since $\tau=1$ at $a$, it stays positive nearby. The resulting rational Cayley map and joint denominator clearing give integer coefficients. Translating gains back preserves strict properness, coprimality, numerator zeros and the degree. For $r=1$, $G_d(z)=[2/(g_1-g_0)]/[z-(g_1+g_0)/(g_1-g_0)]$ gives exactly the requested interval.


## Literature and priority

- E. N. Gryazina and B. T. Polyak, *Geometry of the Stability Domain in the Parameter Space: D-decomposition Technique*, CDC-ECC 2005, Example 2, [full text](https://skoge.folk.ntnu.no/prost/proceedings/cdc-ecc05/pdffiles/papers/0035.pdf). They give an explicit family of discrete-time pencils with $\lfloor n/2\rfloor$ stability intervals. Their construction provides many intervals, with the locations set by their polynomial family.
- J. Bu, A. Mesbahi and M. Mesbahi, *On Topological Properties of the Set of Stabilizing Feedback Gains*, IEEE Transactions on Automatic Control, DOI [10.1109/TAC.2020.2992510](https://doi.org/10.1109/TAC.2020.2992510), [full text](https://arxiv.org/pdf/1904.08451). Gives the SISO component upper bound and examples. The authors call their upper bound tight.
- H. Feng and J. Lavaei, *Connectivity Properties of the Set of Stabilizing Static Decentralized Controllers*, SIAM Journal on Control and Optimization, [DOI 10.1137/19M123765X](https://doi.org/10.1137/19M123765X). Related results on disconnected stabilizing-gain sets.

The accompanying synthesis program implements the continuous-time positive-gain construction in Sections 1–3. Section 5 gives constructive proofs for the full-real-axis continuous and discrete claims. The five-state exact numerical certificate checks the continuous-time example.

The proposed contribution is simultaneous inverse prescription of the complete real stabilizing-gain set in continuous and discrete time, with minimum order, a minimum-phase numerator and an integer realization for rational gains. The surveyed sources do not establish this joint assertion. Exhaustive priority and independent peer review remain open.
