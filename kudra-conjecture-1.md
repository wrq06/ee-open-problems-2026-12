# A finite test for diagonal preservers of real Hurwitz stability

This note addresses Conjecture 1 in Michał Kudra, *The idealizer of the semigroup of stable polynomials*, [arXiv:2605.07628v2](https://arxiv.org/pdf/2605.07628), June 2026. The author proved necessity for every degree, and sufficiency through degree five. We prove sufficiency for every degree.

## Statement

For a strictly positive sequence $b=(b_0,\ldots,b_n)$, write $T_b(\sum f_js^j)=\sum b_jf_js^j$. Let $X_n$ consist of those $b$ for which $T_b f$ is Hurwitz for every positive-leading real Hurwitz polynomial of every degree $1\le m\le n$. For $k\ge 0$ define
$$
 Q_{2d}(s)=(1+s^2)^d,\qquad Q_{2d+1}(s)=(1+s)(1+s^2)^d.
$$
Let $Y_n$ consist of those $b$ for which each $T_b(s^\ell Q_k)/s^\ell$ has all its zeros in the closed left half-plane, whenever $k\ge2,\ \ell\ge0,\ \ell+k\le n$.

**Theorem.** $X_n=Y_n$ for every $n$. In fact, at most two of these tests suffice: take offsets $0$ and $1$, and for each take its largest admissible odd basic degree. Discard tests of degree less than three. Both retained tests are individually necessary when $n\ge4$.

Necessity also follows by applying $T_b$ to the strictly stable approximants $[s^\ell Q_k(s)]_{s\mapsto s+\varepsilon}$, then taking $\varepsilon\downarrow0$ and removing the zero factor. We establish the converse below.

## Two facts about real-rooted polynomials

Call a real rational function *of Stieltjes form* if it can be written as
$$
 R(z)=c+\sum_j\frac{u_j}{z+\alpha_j},\qquad c\ge0,\quad u_j>0,\quad\alpha_j>0.
$$
The empty sum is allowed. Such functions have nonpositive imaginary part in the open upper half-plane, and $zR(z)$ has nonnegative imaginary part there, since $z/(z+\alpha)=1-\alpha/(z+\alpha)$. If $R$ is nonzero, $1/R$ has nonnegative imaginary part there, with the usual constant case understood.

First, write a positive-coefficient polynomial as $E(s^2)+sO(s^2)$ with $m=2d$ or $2d+1$. If it is strictly Hurwitz, Hermite–Biehler interlacing gives $E(z)$ exactly $d$ distinct negative zeros $-\alpha_i$, and
$$
 O(z)/E(z)=c+\sum_{i=1}^{d}\frac{\rho_i}{z+\alpha_i}
$$
with $\rho_i>0$, $c=0$ when $m$ is even and $c>0$ when $m$ is odd. In fact, if the roots of $E$ are numbered from largest to smallest, the signs of $O$ and of $E'$ at each such root agree by the alternation, so all residues are positive. For a quasi-stable polynomial with positive extreme coefficients and both parity parts nonzero, the same conclusions hold weakly: $E$ has only negative zeros and $O/E$ is of Stieltjes form after canceling common roots. To see it, factor out all imaginary-axis conjugate pairs $s^2+\alpha$, $\alpha>0$. This removes the corresponding common factors of $E$ and $O$; the remaining factor is strictly Hurwitz or constant. Conversely, if $E$ has only negative zeros and $O/E$ is of Stieltjes form, then $E(s^2)+sO(s^2)$ is quasi-stable. Indeed, for $\operatorname{Re}s>0$, $E(s^2)\ne0$ and $sO(s^2)/E(s^2)$ has nonnegative real part by
$$
 \frac{s}{s^2+\alpha}=\tfrac12\left(\frac1{s-i\sqrt\alpha}+\frac1{s+i\sqrt\alpha}\right).
$$

Second, suppose $A,B$ have degree $d$, strictly positive coefficients, and only negative zeros. Suppose $B/A$ is of Stieltjes form. For any degree-$d$ polynomial $P=\sum p_jz^j$ with only negative zeros and positive leading coefficient, let $M_P$ multiply coefficient $j$ by $p_j/\binom{d}{j}$. Then $M_PA,M_PB$ have only negative zeros and $(M_PB)/(M_PA)$ is of Stieltjes form.

The orientation argument is classical in the theory of multiplier sequences: compare M. N. Chasse, [*Linear preservers and entire functions with restricted zero loci*, Lemma 127](https://math.hawaii.edu/home/talks/thesis.pdf). We give details to cover common roots and the constant-ratio case. The finite Pólya–Schur criterion says $M_P$ preserves real-rootedness on all real polynomials of degree at most $d$: its binomial symbol is $P$. Every real pencil $uA+vB$ is real-rooted or identically zero. For nonproportional $A,B$ and $v\ne0$, this follows at once since $B/A$ has strictly negative imaginary part in the upper half-plane, so it cannot equal $-u/v$ there, and $A$ has no zeros there. Thus the transformed pencil has the same property. The transformed polynomials have positive coefficients, hence only negative roots. If $B/A$ is constant there is nothing else to check. Otherwise, the transformed ratio cannot take any real value at any point of the upper half-plane: the transformed pencil is real-rooted, and the two polynomials are not proportional since $M_P$ is invertible. The imaginary part therefore has constant strict sign in that half-plane. Its sign is negative near zero because
$$
 \left(\frac{M_P B}{M_P A}\right)'(0)
 =\frac{p_1/\binom d1}{p_0}\left(\frac BA\right)'(0)<0.
$$
After cancellation, its poles are negative, simple, and have strictly positive residues: any higher order pole would yield both signs of the imaginary part along rays in the upper half-plane, and a simple pole with a negative residue would yield positive imaginary part immediately above it. The ratio has a positive finite limit at infinity. This proves the second fact. The case $d=0$ involves only positive constants.

## Sufficiency of the finite tests

Suppose $b\in Y_n$. Fix $m\le n$ and a strictly Hurwitz input $f=E(s^2)+sO(s^2)$ as above. Define the following diagonal coefficient operators whenever their argument has the degree required below:
$$
 A:z^j\mapsto b_{2j}z^j,\qquad B:z^j\mapsto b_{2j+1}z^j,\qquad
 A_+:z^j\mapsto b_{2j+2}z^j .
$$
Then $T_b f=(AE)(s^2)+s(BO)(s^2)$. The even test $Q_{2d}$ ensures that $A(1+z)^d$ has only negative roots. Applying $M_E$, or the finite multiplier theorem directly, shows that $AE$ also has only negative roots. For $d=0$ this is vacuous.

If $m=2d+1$ the unshifted odd test $Q_{2d+1}$ and the first fact imply that $B(1+z)^d/A(1+z)^d$ is of Stieltjes form. Both polynomials have only negative roots (use Hermite–Biehler, or partial fractions for the numerator). By the second fact with $P=E$, the ratio $BE/AE$ is of Stieltjes form.

For $d\ge1$, put $P_i=E/(z+\alpha_i)$, a degree-$(d-1)$ polynomial with only negative zeros. The unshifted and once-shifted odd tests of degree $2d-1$ respectively give the two Stieltjes ratios
$$
 \frac{B(1+z)^{d-1}}{A(1+z)^{d-1}},\qquad
 \frac{A_+(1+z)^{d-1}}{B(1+z)^{d-1}}.
$$
In the once-shifted test the even coefficients after removing the factor $s$ are $b_1,b_3,\ldots$, and the odd ones are $b_2,b_4,\ldots$. When $d=1$ both ratios are simply positive constants; no degree-one test is required. By the second fact,
$$
 R_i=\frac{BP_i}{AP_i},\qquad S_i=\frac{A_+P_i}{BP_i}
$$
are both of Stieltjes form. Using $E=(z+\alpha_i)P_i$ we get
$$
 \frac{AE}{BP_i}=\frac{\alpha_i}{R_i}+zS_i .
$$
Its imaginary part is strictly positive in the upper half-plane: the first summand has nonnegative imaginary part, and the second has strictly positive imaginary part since the constant at infinity in $S_i$ is positive. Its reciprocal $BP_i/AE$ thus has strictly negative imaginary part. The denominator $AE$ has only negative roots and exceeds the numerator in degree by one. As in the proof of the second fact, partial fractions show $BP_i/AE$ is of Stieltjes form.

Applying $B$ to the *polynomial* identity $O=cE+\sum_i\rho_iP_i$ now gives
$$
 \frac{BO}{AE}=c\frac{BE}{AE}+\sum_i\rho_i\frac{BP_i}{AE}.
$$
Omit the first term when $m$ is even, so no odd coefficient beyond the degree is needed. Every summand is of Stieltjes form and the coefficients are nonnegative. The first fact gives quasi-stability of $T_bf$.

Finally the strictly positive diagonal map $T_b$ is an invertible linear map in the real coefficient space of degree at most $m$. Its image of the open strictly Hurwitz set is open. Within the open positive-coefficient locus, a quasi-stable polynomial $G$ with an imaginary-axis zero cannot be an interior point of the quasi-stable set: $G(s-\varepsilon)$ is arbitrarily close and has a zero with positive real part. Since every point of the open image is quasi-stable, all are strictly Hurwitz. This proves the theorem.

## At most two tests, with neither redundant

To prove the sharpening, retain at each offset $\ell=0,1$ only its largest allowable odd test, of degree $2D+1$. For the two parity polynomials at this offset we must descend from binomial weight $\binom Dj$ to $\binom dj$ for any $d\le D$. On either polynomial the same coefficient operator
$$
 L_{D,d}: \sum_{j=0}^D c_jz^j\ \longmapsto\
 \sum_{j=0}^d \frac{\binom dj}{\binom Dj}\,c_jz^j
$$
does this. It preserves real-rootedness: reverse in nominal degree $D$, differentiate $D-d$ times, reverse in nominal degree $d$, and divide by $D!/d!$. Thus it preserves all real-rooted pencils. For a pair initially giving a Stieltjes ratio, the transformed ratio also has that orientation. If the pair is proportional the result is immediate. Otherwise the derivative of the ratio at zero is strictly negative and is multiplied by $d/D>0$ for $d\ge1$. Consequently the transformed pair is nonproportional, and the pencil and sign argument in the second fact applies. For $d=0$ both symbols are positive constants.

This obtains every odd test at offsets $0,1$ used in the sufficiency proof. The even test for $AE$ can be eliminated as well. When $d\ge1$, take any $P_i$ and retain the identity $AE/(BP_i)=\alpha_i/R_i+zS_i$. Its right side has strictly positive imaginary part in the open upper half-plane. Since $BP_i$ has only negative roots, $AE$ has no zero in the upper half-plane, hence only real zeros. As it has positive coefficients, all those zeros are negative. For $d=0$ the statement is immediate. No other tests were used. This proves the two-test criterion. The necessity proof for $X_n$ shows the two tests imply all the original tests, including the internal windows at higher offsets.

For $n\ge4$, dropping either of the two exhibited tests can misclassify a multiplier. Write $D=\lfloor(n-1)/2\rfloor$. With $b_{2j}=1$ and $b_{2j+1}=D+1-j$, the unshifted top test has parity ratio $1+D/(1+z)$, of Stieltjes form. The shifted top ratio has positive derivative at zero since $b_1>b_3$ and all even coefficients equal one, so its test fails. In the opposite direction take $b_0=2$ and all other $b_j=1$. Every shifted top test is exactly its original basic polynomial, but the unshifted top ratio has positive derivative at zero. For $n=1,2$ the criterion uses no tests; for $n=3$ it uses the single unshifted cubic test.

For positive rational coefficients, the accompanying [Python decision procedure](idealizer.py) evaluates the binomial polynomials exactly. To test quasi-stability it removes the GCD of the even and odd parts, checks its negative real roots by exact Sturm counting, and applies Routh reduction to the remaining polynomial.

## Sources and scope

- M. Kudra, [arXiv:2605.07628v2](https://arxiv.org/pdf/2605.07628), Conjecture 1, Sections 1 and 3, and Corollary 4 (Schur–Szegő composition in the specialization $k=l=-1$).
- For the finite multiplier characterization with binomial symbol, see P. Brändén, “On linear transformations preserving the Pólya frequency property,” *Transactions of the AMS* 358 (2006), 3697–3716, the finite multiplier theorem in Section 3.1 ([author version, Theorem 3.12](https://www.math.chalmers.se/Math/Research/Combinatorics/preprints/branden/realpol.pdf)), or the Schur–Szegő composition in Kudra, Corollary 4. In the latter specialization, multiplying by the harmless constant $1/d!$ yields division of coefficient $j$ by $\binom dj$.

## The quasi-stable variant and its degree convention

Kudra's $\mathcal H_m^\star$ consists of degree-$m$ polynomials with strictly positive leading and constant coefficients, nonnegative intermediate coefficients, and zeros in the closed left half-plane. Section 5 writes the preservation requirement as $T_b(\mathcal H_m^\star)\subseteq\mathcal H_m^\star$ for **each** $m\le n$, but also proposes adding purely even multipliers in even degree to the test set $Y_n^\star$.

With the written requirement of exact degree, the explicitly defined set $X_n^\star$ is precisely $X_n$ for all $n$. Indeed, applying preservation to $(1+s)^m$ forces $b_m>0$ for every $m$. For positive coefficients $b$, preservation of the closed stability condition implies preservation of the strict condition by openness of the invertible diagonal map, and the converse follows by approximating a quasi-stable polynomial $f(s)$ with $f(s+\varepsilon)$. Thus Conjecture 2 under its exact-degree formula is true for odd $n$ by Conjecture 1, and false for every even $n=2d\ge2$. For all such $n$ take $b_{2j}=1$, $b_{2j+1}=0$. Its even binomial tests are $(1+z)^\nu$, so it belongs to $Y_n^\star$, whereas $T_b(1+s)=1$ has degree zero. The additional request that $X_n^\star$ contain *every* element of $\mathcal H_n^\star$ is incompatible with preserving the exact degree of every lower-degree input in even dimensions: the polynomial $(1+s^2)^d$ itself loses the degree of $1+s$.

There is a natural version in which output quasi-stability is evaluated at the actual output degree, including a nonzero constant. For this version, **the proposed $Y_n^\star$ is precisely the preserver class in every degree**. To see that the list is exhaustive, apply a putative preserver to $(1+s)^n$. The output, which has exactly the same coefficient support as $b$, is quasi-stable with positive endpoints. Its real factorization consists of positive linear factors and quadratic factors $s^2+c s+d$ with $c\ge0$, $d>0$. If all factors have $c=0$ and none is linear, its support is all even exponents from 0 to $n$. Otherwise one dense linear or quadratic factor times the even quadratic factors fills all the degrees, and the remaining dense factors preserve this property. Thus all coefficients $b_i$ are positive, or $n=2d$ and precisely the even coefficients are positive.

In the dense case, degree cannot drop and the preceding proof applies. In the purely even case, $T_b$ acts on the even part $E(s^2)$ of its input; Hermite–Biehler and approximation give that $E$ has only negative real zeros (or is a nonzero constant). The single finite multiplier test
$$
  \sum_{j=0}^{d}\binom{d}{j}b_{2j} z^j
    \quad\text{has only real negative zeros}
$$
is sufficient by the bounded-degree Pólya–Schur theorem and necessary by applying $T_b$ to $(1+s^2)^d$. It implies all lower tests in $Y_n^\star$ by degree reduction. This classification concerns the positive-endpoint convention of the paper; hence identically zero outputs never occur.
