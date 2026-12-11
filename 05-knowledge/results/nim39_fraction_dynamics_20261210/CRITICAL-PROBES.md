# Which critical-rank observers see every norm-circle label?

Set $s=2^t$, $q=s^2$, $k=\mathbb F_s$, $E=\mathbb F_{s^2}$ and $F=\mathbb F_{s^4}$. The physical labels are $U=\{u\in F:u^{q+1}=1\}$. A space $W\subset F$ of $t$ independent binary test coefficients gives the output vector $(\operatorname{Tr}_{F/2}(wu))_{w\in\mathrm{basis}(W)}$. At $s=65536$, this means 16 unknown bits after the 48 initial readings. The earlier Hasse bound covers arbitrary tests through $t-1$ bits, and a subfield gives a counterexample with $t+1$ bits. [Rank boundary and physical model](NORM-BOARD-PROBES.md)

**PROVED at the borderline.** At $t=16$, all outputs occur whenever $W$ shares at least eleven dimensions with any scalar subfield line $a k$. Independently, a uniformly chosen rank-16 observer hits all outputs with probability greater than $1-2^{-15}$. The worst unrestricted observer remains **OPEN** here. At the smaller rungs $q=4,16,256$ the largest bit counts guaranteed to hit every nonzero target for every observer are exactly $1,1,3$, respectively.

## Perturbing the subfield directions

Write $T_a(u)=\operatorname{Tr}_{F/k}(au)$ for $a\ne0$. Suppose $\dim_{\mathbb F_2}(W\cap ak)=t-j$. For **each** nonzero $b\in k$, each bit pattern on $j$ additional independent tests extending the intersection is assumed on the fiber $T_a(u)=b$ at least
$$
 \frac{s+1-[2+8(2^j-1)]\sqrt s}{2^j} \tag{1}
$$
times. The positive lower bound includes every choice of these extra binary tests, without requiring them to factor through a relative trace to $E$.

Here is the fiber calculation. Over the algebraic closure of $k$, the norm-one torus has coordinates $x,y\ne0$ corresponding to two neighboring conjugates $u,u^s$; their next two conjugates are $x^{-1},y^{-1}$. This follows by splitting $F\otimes_k\bar k$ into its four embeddings and imposing the two norm equations. Thus $T_a=b$ has equation
$$
 ax+a^{s^2}/x+a^s y+a^{s^3}/y=b.
$$
In the torus a vanishing of both partial derivatives forces each of the two opposite pairs of terms to cancel, hence $b=0$. For $b\ne0$ the compactification in $\mathbb P^1\times\mathbb P^1$ is smooth also at its four boundary corners: at $(0,0)$ the first-order terms are $a^{s^2}y+a^{s^3}x$, and inversion gives the same test at the others. A smooth divisor of bidegree $(2,2)$ is geometrically connected here, since two effective components could avoid intersecting only if all components were fibers of one ruling. The genus is one by adjunction. Frobenius permutes the four corners cyclically by swapping the two parameters and inverting one. Consequently none is $k$-rational and the Hasse bound gives at least $s+1-2\sqrt{s}$ physical points on this fiber.

For $w/a\notin k$, the function $T_w$ has a simple pole at each of these four corners. At a corner exactly two of its Laurent terms can have poles and their leading terms cancel only if the corresponding two conjugates of $w/a$ are equal. The two conjugating exponents differ by an odd step in the four-cycle, forcing $w/a\in k$. Thus $z^2+z=T_w$ gives a geometrically connected double cover of genus five: each simple pole contributes two to the different. The difference in $k$-point counts between cover and base equals the binary additive-character sum, with no rational boundary corrections. Its absolute value is at most $8\sqrt s$: the base Jacobian contributes its two Frobenius eigenvalues to those of the cover, leaving eight eigenvalues of modulus $\sqrt s$. Equivalently this is the additive character bound with four geometric simple poles on a genus-one curve. [Artin–Schreier character bound, Proposition 5.4.4](https://pure.tue.nl/ws/files/2358977/200311839.pdf#page=64)

Every nonempty sum of the $j$ additional test coefficients lies outside $ak$. Expand their pattern indicator into binary characters and use the two point-count bounds to obtain (1). Prescribing the intersection tests fixes $T_a$ in an affine subset of $k$ of size $2^j$ by the nondegenerate trace pairing on $k$. If $j\ge1$ this subset contains a nonzero $b$. For $j=0$ the sole exceptional target $b=0$ is also attained: choose $u\in U$ with $au\in E$, possible since $F^*=U E^*$ and these factors have coprime orders. Its relative trace to $E$ is then zero. At $s=65536$, $2+8(2^5-1)=250<\sqrt{s}=256$. This proves the eleven-dimensional intersection assertion. In particular a single scalar-line observer can have a singleton zero fiber while still hitting every target; the count (1) deliberately requires $b\ne0$.

## Another class of safe relative-trace observers

At the same rung let $\pi(u)=u+u^q\in E$ and take the quotient of $E$ by any 16-dimensional binary space $B$ containing a scalar line $\beta\mathbb F_{256}$. This critical-rank observer hits every target. Its zero target is attained by $u=1$. Every other fiber $Y=a+B$ in the trace coordinate is a 16-dimensional affine space avoiding zero. It has the same size as $\beta k$ and cannot be contained in that linear space, so choose $y\in Y$ with $z=y/\beta\notin k$. Then $z$ has degree four over $k_0=\mathbb F_{256}$, since $E/k_0$ has degree four and its only quadratic intermediate field is $k$.

All $y+\beta v$ with $v\in k_0$ belong to $Y$. The trace-image criterion in the earlier note asks for absolute trace one of their reciprocals. Put
$$
 R(v)=\operatorname{Tr}_{E/k_0}\!\left(\frac{\beta^{-1}}{v+z}\right)
 =\sum_{i=0}^3\frac{(\beta^{-1})^{256^i}}{v+z^{256^i}},
$$
where $v$ is held fixed during coefficient conjugation. Its four distinct simple poles are all nonrational. The curve $w^2+w=R(v)$ has genus three and two rational points above infinity. If the desired trace were zero throughout $k_0$, the curve would have $2\cdot256+2$ rational points, exceeding $257+6\sqrt{256}=353$. Thus some trace in $Y$ comes from a physical label. This rules out nonlinear-looking binary changes in the other eight basis directions of $B$.

## The fraction of arbitrary observers that can fail

Let $N=q+1$, let a random binary linear map $F\to\mathbb F_2^h$ have independent uniform rows, and put $M=2^h$. For any specified target $z$, its $N$ incidence indicators on $U$ are four-wise independent Bernoulli variables of mean $p=1/M$ at the even-$m$ rungs $q=2^m$. Indeed any four distinct labels are binary independent there: $3\nmid q+1$ excludes triples and the norm circle has unique sums of distinct unordered pairs. Independent row evaluations then give the assertion. [Four-point and three-point checks](PETERSEN-CIRCLES.md)

The probability of missing $z$ is at most
$$
 K^{-1},\qquad K=1+\frac{N}{M-1}+\frac{\binom N2}{(M-1)^2}. \tag{2}
$$
To prove it, standardize each indicator $I_u$ as $X_u=(I_u-p)/\sqrt{p(1-p)}$. The products $X_S=\prod_{u\in S}X_u$ for $|S|\le2$ are orthonormal by four-wise independence. At the all-zero incidence vector these products take values $a_S=(-\sqrt{p/(1-p)})^{|S|}$. The sum $\sum_S a_SX_S$ is then $K$, whereas its second moment is $\sum_Sa_S^2=K$. This proves (2). A union bound over targets and conditioning on full row rank give failure probability at most
$$
 \frac{M}{K[1-(M-1)/q^2]}.
$$
Indeed a specified nonzero row combination vanishes on all of $F$ with probability $q^{-2}$. At $q=2^{32}$ and $h=16$ the displayed upper bound is less than $0.000030516<2^{-15}$, including the zero target. This says how many observers can fail while allowing individual worst cases.

## The exact small critical rungs

The relative trace image of $U$ in $E$ contains zero and exactly those nonzero $y$ with $\operatorname{Tr}_{E/2}(1/y)=1$. Consequently any affine $t$-flat $a+B$ disjoint from zero and consisting entirely of reciprocal-trace-zero values gives a missing nonzero quotient target at rank $t$. [Quadratic trace-image proof](NORM-BOARD-PROBES.md)

**FINITE-EXACT.** Use the polynomial basis over $\mathbb F_2$, writing coefficients as binary integers with constant coefficient in bit zero.

| $q$ | Modulus | $a$ | Binary basis of $B$ | Result |
|---:|---|---:|---|---|
| $16$ | $X^4+X+1$ | 1 | $6,10$ | Four forbidden trace values |
| $256$ | $X^8+X^4+X^3+X+1$ | 1 | $2,13,81,177$ | Sixteen forbidden trace values |

Every element of each indicated affine flat has reciprocal of trace zero and avoids zero. These two observers miss a nonzero class. All ranks below $t$ are already universally covered by the Hasse estimate. At $q=4$ each nonzero single bit attains one since the norm circle spans $F$; the subfield obstruction at $t+1=2$ gives the first failure. The exact 16-bit worst case at $q=2^{32}$ is independent of these finite examples.

Run `python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/critical_probes.py` to check the finite witnesses, their affine dimensions and the rational probability bound.
