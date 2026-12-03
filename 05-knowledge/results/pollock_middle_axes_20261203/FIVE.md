# Five positive tetrahedra on almost every prescribed height

Write $F(u)=(u^3-u)/6=T_{u-1}$ for $u\ge2$, and
$$
g(x)=F(6x)=36x^3-x.
$$
This proof uses centered indices divisible by six throughout. The restriction removes the troublesome primes of the derivative and still leaves a positive singular series at every target. The earlier equal-center two-pair family has density zero as a set of represented heights. Here all five indices are independent. [Previous density obstruction](../pollock_hadwiger_pythagorean_hinge_20261129/README.md) · [Earlier finite coverage](../pollock_ferrers_local_moves_20261203/SHELLS.md)

**PROVED.** For every $\epsilon>0$, outside $O_\epsilon(X^{5/6+\epsilon})$ integers $N\in[X,2X]$ there are $\gg X^{2/3}$ ordered solutions
$$
                 N=g(x_1)+g(x_2)+g(x_3)+g(x_4)+g(x_5)
$$
in positive integers. The $x_i$ may be required to lie in five fixed, mutually disjoint positive intervals scaled by $X^{1/3}$. In particular the five summands are distinct. This is an application of classical Weyl differencing and the circle method with the local factors worked out for this polynomial. We do not claim priority for an unrestricted density-one result.

**Consequences.** For every large $X$ there is a run of $\gg_\epsilon X^{1/6-\epsilon}$ consecutive targets in $[X,2X]$, each with the stated representations. Order the exceptional integers and take the largest intervening gap. Moreover all but $O_\epsilon(X^{5/6+\epsilon})$ primes $p\in[X,2X]$ have both $p$ and $7p$ represented in this way, using scale $(7X)^{1/3}$ for the second target. This follows by pulling back the two exceptional sets under the injective maps $p\mapsto p,7p$ and is a density-one assertion among primes by the prime number theorem. The two representations may be chosen independently. The proof gives the same conclusion for any fixed finite packet of positive integer dilates, with constants depending on the packet.

## The main term is positive at every target

Set $P=X^{1/3}$ and $e(t)=\exp(2\pi it)$. Choose smooth nonnegative weights $w_i\le1$ on five disjoint subintervals of $(0,1)$. For $i=1,2,3,4$ take supports around $i/50$ of radius $1/1000$, positive around their centers. For $i=5$ take support inside $(0.29,0.39)$, positive on $[0.295,0.385]$. Let $f_i(\alpha)=\sum_x w_i(x/P)e(\alpha g(x))$, and $R(N)$ be the $N$th Fourier coefficient of $\prod_i f_i$. The corresponding unweighted count dominates $R(N)$.

For $(a,q)=1$, write $S(q,a)=\sum_{r\bmod q}e(ag(r)/q)$. For $p=2,3$ the map $g$ is a permutation modulo each power of $p$: it reduces to $-x$ and its derivative is a unit, so each lift is unique. These complete sums vanish. For $p\ge5$ one has
$$
 |S(p^h,a)|\le 2p^{h/2}\quad(h\ge1).
$$
At $h=1$ this is Weil's additive-character bound for a cubic of degree prime to $p$. At $h=2l$, write $x=u+p^lv$. Summation over $v$ vanishes unless $g'(u)=108u^2-1=0\bmod p^l$; there are at most two such $u$. Their roots are simple as $216u$ is a unit. At $h=2l+1\ge3$, first sum over the shifts by $p^{l+1}$; what remains is $p^l$ times a sum over residues $u\bmod p^{l+1}$ with $g'(u)=0\bmod p^l$. Each one of at most two roots modulo $p^l$ contributes a quadratic Gauss sum over its $p$ lifts, of magnitude $\sqrt p$: Taylor expansion at the root has nonzero quadratic coefficient $a g''(u)/2\bmod p$. CRT therefore gives $|q^{-1}S(q,a)|\le2^{\omega(q)}q^{-1/2}$. [Weil's prime-modulus theorem](https://doi.org/10.1073/pnas.34.5.204)

Define
$$
 A_q(N)=\sum_{(a,q)=1\bmod q}(q^{-1}S(q,a))^5 e(-aN/q).
$$
Its absolute value is $\ll_\epsilon q^{-3/2+\epsilon}$ uniformly in $N$. Thus the multiplicative series $\mathfrak S(N)=\sum A_q(N)$ is an absolutely convergent Euler product. By additive orthogonality, the partial local sum $\sum_{h=0}^H A_{p^h}(N)$ equals $p^{-4H}$ times the number of solutions modulo $p^H$. At $p\ge5$ the image of $g$ modulo $p$ contains at least $\lceil p/3\rceil$ elements by the degree bound. Four copies cover the field by the Cauchy–Davenport inequality (also at $p=5,7$). Use a zero fifth coordinate; its derivative is $-1$. Each resulting solution has $p^{4(H-1)}$ lifts and the local factor is at least $p^{-4}$. For the large primes use the sharper lower bound $1-32/(p^{3/2}-1)$ from the complete sums. Together with the unit factors at 2 and 3 this proves $\mathfrak S(N)\ge c_0>0$ **uniformly for every $N$**.

For the archimedean factor set $G_P(t)=36t^3-P^{-2}t$. The density $J_P(s)$ of the sum of the five $G_P(t_i)$ under weights $\prod_i w_i(t_i)\,dt_i$ is bounded below uniformly for $1\le s\le2$ and large $P$. Indeed, for $t_1,\ldots,t_4$ in sufficiently small neighborhoods of their centers the last equation $G_P(t_5)=s-\sum_{i\le4}G_P(t_i)$ has its root in the interior of $[0.295,0.385]$, with derivative bounded above and away from zero. Changing variables in that last integral proves the claim.

## Major arcs and the remaining obstruction

Fix $0<\eta<1/4$ and let $Q=P^{1-\eta}$. The major arcs on the circle are
$$
 q\le Q,\quad (a,q)=1,\quad |q\alpha-a|\le Q/P^3.
$$
They are disjoint for large $P$ by rational spacing. At $\alpha=a/q+\gamma$, Poisson summation along residue classes gives
$$
 f_i(\alpha)=q^{-1}S(q,a)P\int w_i(t)e(P^3\gamma G_P(t))\,dt+O_{A,\eta}(P^{-A})
$$
for any fixed $A$. In a nonzero Poisson frequency $h$ the linear phase has derivative $|h|P/q$ while the polynomial part and its derivatives are $O(Q/q)$. Repeated integration by parts gives a bound $O_B(P(q/(P|h|))^B)$ before summing over $h\ne0$, using the trivial bound $q$ for the twisted complete sum. Since $q/P\le P^{-\eta}$, arbitrary powers are saved. The zero-frequency integrals decay rapidly as functions of $z=P^3\gamma$ by the same argument, since $G'_P$ is bounded away from zero on all five supports.

Changing variable to $z$ and extending the integrals and singular series shows that the major-arc coefficient equals
$$
             P^2\mathfrak S(N)J_P(N/X)+o(P^2)
$$
uniformly in $N\in[X,2X]$. For example for $q\le\sqrt Q$ the omitted integral starts at $|z|\ge\sqrt Q$ and decays faster than any power. For $q>\sqrt Q$ use the uniform absolute convergence of the series and the bounded integral. The Fourier inversion defining $J_P$ is absolutely convergent.

On the minor arcs Weyl's inequality gives $|f_i|\ll_{\eta,\delta}P^{3/4+\eta/4+\delta}$ for every $\delta>0$. To handle the fixed leading coefficient 36, approximate $36\alpha$ by $a/q$ via Dirichlet with $q\le P^3/Q$ and $|36q\alpha-a|\le Q/P^3$ (round the Dirichlet parameter at a cost of an immaterial fixed constant). If $36q\le Q$ this places $\alpha$ in a major arc. Otherwise the cubic Weyl bound $P^{1+\delta}(q^{-1}+P^{-1}+q/P^3)^{1/4}$ applies with $q\gg Q$. Integer cutoffs can equivalently be chosen with the Dirichlet parameter $\lceil P^3/Q\rceil$. Partial summation admits the smooth weights; the bound for every shorter partial sum follows by multiplying out the powers of its own length in the Weyl estimate. [Weyl's inequality and the differencing proof, Wooley §§3–4](https://www.math.purdue.edu/~twooley/2023ant/2023antnotes.pdf)

For clarity the required eighth moment works for the actual inhomogeneous $g$. The unweighted fourth moment is $O_\delta(P^{2+\delta})$: for a nonzero difference $m=g(x+h)-g(x)$ the integer $h$ divides $m$, and each $h$ leaves a quadratic equation for $x$. The diagonal at difference zero costs $O(P^2)$ since $g$ is strictly increasing on positive integers. Twice applying Weyl differencing gives $|f|^4\ll P\sum_{h,k}\sum_{x\in I(h,k)}e(\alpha\Delta_h\Delta_k g(x))$ for the unweighted sum $f$ over $[1,P]$; this is the squared inner-sum form before taking individual absolute values. Multiply by $|f|^4$, integrate, and count by orthogonality. For a nonzero four-variable difference $m$ the equation
$$
            108hk(2x+h+k)=m
$$
has $O_\delta(P^\delta)$ solutions by the divisor bound. At zero it has $O(P^2)$ triples, multiplied by the fourth moment. Thus $\int|f|^8\ll_\delta P^{5+\delta}$. The weighted eighth moments are bounded by this same unweighted solution count.

Write $E(N)$ for the minor-arc Fourier coefficient. Bessel's inequality, the supremum bound on $f_5$, and Hölder on the other four factors give
$$
 \sum_N |E(N)|^2
 \ \ll_{\eta,\delta}\ P^{3/2+\eta/2+\delta}\,
       \prod_{i\le4}\left(\int |f_i|^8\right)^{1/4}
 \ \ll_{\eta,\delta}\ P^{13/2+\eta/2+2\delta},
$$
where arbitrarily small divisor-loss exponents have been absorbed into $\delta$. A target with $R(N)$ below half the uniform major-arc lower bound must have $|E(N)|\gg P^2$. Divide by $P^4$, then choose $\eta,\delta$ sufficiently small in terms of $\epsilon$. This proves the exception bound $O_\epsilon(X^{5/6+\epsilon})$.

**OPEN pointwise step.** A sufficient condition for an unrestricted five-term tail is $E(N)=o(P^2)$ uniformly for this constrained family (even the appropriate one-sided inequality with a small enough constant suffices). The mean-square bound does not imply this. This identifies a specific obstruction after all local and real factors have been controlled; a failure for the restricted indices would still leave other five-term layouts available.

## One marked index across both heights and all five Platonic solids

**PROVED using Hua's four-value density theorem.** Put $P=X^{1/3}$ and $I=\mathbb Z\cap[P/24,P/12]$. For all but $o(X/\log X)$ primes $p\in[X,2X]$, all but $o(P)$ indices $z\in I$ work simultaneously for the two heights $p,7p$ and all five Platonic solids. At each height there are five positive tetrahedral rows including $F(6z)$, five cubes including $(6z)^3$, five octahedral rows including $O(6z)$, five icosahedral rows including $I_c(6z)$ and five dodecahedral rows including $D_c(6z)$. The ten completions may differ and each may repeat values. The common datum across shapes is the marked index, centered for tetrahedra. Within each shape the two heights share the same actual row. This conclusion allows the prime and the mark to vary; it does not assert that a particular prime or a particular fixed mark always works. Any fixed finite packet of positive dilates works by the same proof.

Hua's four-summand theorem states that almost every positive integer is a sum of four nonnegative-index values of a primitive integer-valued cubic with positive leading coefficient, apart from two specified polynomial residue classes modulo 16 and 9. Apply it to $g(x+1)=36x^3+108x^2+107x+35$. In Hua's basis $(x^3-x)/6,(x^2-x)/2,x,1$ the coefficients are $(216,216,251,35)$ and the first three have gcd one. Every polynomial in his first exceptional class is invariant under $x\mapsto x+8$ modulo 16; ours changes by 8. Every polynomial in his second exceptional class is invariant under $x\mapsto x+3$ modulo 9; ours changes by $-3$. Thus the set $D$ of positive integers missing from **four positive** $g$-values satisfies $|D\cap[1,Y]|=o(Y)$. This density statement alone would allow $D$ to contain all the primes. [Hua's statement, abstract 280, p. 420](https://www.ams.org/journals/bull/1940-46-05/S0002-9904-1940-07211-8/S0002-9904-1940-07211-8.pdf#page=20)

The same four-row density applies to positive values of $O(3x)=18x^3+x$: after replacing $x$ by $x+1$ the coefficient triple is $(108,108,127)$, and the shifts 8 and 3 respectively change the unshifted value by 8 modulo 16 and by 3 modulo 9. For $I_c(x)=5x^2(x-1)/2+x$ and $D_c(x)=9x^2(x-1)/2+x$, writing $a=5,9$ gives unshifted coefficient triple $(3a,-a,1)$. An integral shift preserves primitivity since the shift and its inverse are integral in the binomial basis, which is unimodularly equivalent to Hua's basis. At $x=0$ the shifts 8 and 3 change both values by 8 modulo 16 and by 3 modulo 9. Thus Hua's exception classes are excluded even after shifting to require positive indices. For cubes, Davenport proved that almost all positive integers are sums of four positive cubes. Write $D$ for the relevant density-zero exception set in each shape. [Davenport's original theorem](https://doi.org/10.1007/BF02547752) · [Five solid polynomials and duality conventions](../pollock_adaptive_centers_20261203/README.md)

For each shape write $M(z)$ for its chosen mark. The marks are $36z^3-z,216z^3,144z^3+2z,540z^3-90z^2+6z,972z^3-162z^2+6z$, respectively in tetrahedron, cube, octahedron, icosahedron and dodecahedron order. In particular $O(6z)=4F(6z)+6z$ and $(6z)^3=6F(6z)+6z$ record the cube–octahedron seam at the actual mark.

The averaging over $z$ permits the transfer to primes. For fixed $s\in\{1,7\}$ set $A_s(m)=\#\{(p,z):m=sp-M(z),\ p\in[X,2X]\text{ prime},\ z\in I\}$. These residuals are positive since even the largest mark on $I$ is at most $(972/12^3+o(1))X<X$. We claim
$$
                \sum_m A_s(m)^2\ll X P^2/(\log X)^2 .
$$
Pairs with identical marks cost $O(XP/\log X)$. For distinct $z,t$, a common residual requires the prime difference $h=(M(t)-M(z))/s$ to be an integer. The prime-pair upper-bound sieve bounds the count for this difference by
$$
       \ll {X\over(\log X)^2}\prod_{\ell\mid h,\ \ell>2}
                           (1+3/\ell)
$$
uniformly in $0<|h|\ll X$. Indeed at a prime $\ell$ the two translates exclude two classes unless $\ell\mid h$, when they exclude one; the singular factor $(\ell-1)/(\ell-2)$ for $\ell\ge3$ is at most $1+3/\ell$. Odd differences between two large odd primes do not occur. [Selberg sieve, two-linear-form application, Green–Tao](https://arxiv.org/abs/math/0405581) · [Explicit standard upper-bound sieve, Tao](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)

Here the product has bounded mean over all $z\ne t$ in $I$. Enlarge it to the primes of $M(z)-M(t)$, a nonzero integer of size $O(P^3)$. Choose $Y=c\log P$ with fixed $c>0$ small enough that $\prod_{\ell\le Y}\ell\le P^{1/2}$ for large $P$, by Chebyshev's estimate. The logarithm of the product over primes above $Y$ is $O(\log P/(Y\log Y))=O(1)$. Expand the remaining product over squarefree divisors $d$ of that primorial. For $d\le P^{1/2}$, the number of pairs with $d\mid M(z)-M(t)$ is $\ll P^2 3^{\omega(d)}/d$, since a specified value of $M$ has at most three preimages at every prime (the mark is a nonconstant polynomial modulo each prime above 3, and at 2 and 3 the number of classes itself is at most three) and each interval residue is hit $O(P/d)$ times. The resulting Euler product is bounded by $\prod_\ell(1+9/\ell^2)$. This proves the claim.

Cauchy–Schwarz now gives $\sum_{m\in D}A_s(m)=o(XP/\log X)$ because the residuals lie below $14X$. After summing over the ten height–shape pairs and applying Markov's inequality, outside $o(X/\log X)$ primes the number of bad marks is $o(P)$. Formally one can take the square root of the normalized mean loss as the threshold. Whenever all the residuals avoid their respective exception sets, appending the designated marks gives the ten positive diagrams.

A simultaneous witness in the stated mark band is $X=10^8$, $p=100000379$, $7p=700002653$, $z=21$. All ten diagrams use the designated index 126. The table lists the four remaining positive parameters; apply its indicated row polynomial to each.

| Mark | Polynomial for the four remaining rows | Parameters at $p$ | Parameters at $7p$ |
|---|---|---|---|
| $F(126)$ | $F(6x)$ | 29, 43, 108, 112 | 136, 153, 158, 211 |
| $O(126)$ | $O(3x)$ | 22, 48, 131, 146 | 30, 63, 263, 273 |
| $126^3$ | $x^3$ | 6, 132, 283, 418 | 74, 350, 413, 836 |
| $I_c(126)$ | $I_c(x)$ | 29, 70, 80, 334 | 13, 318, 463, 528 |
| $D_c(126)$ | $D_c(x)$ | 17, 68, 122, 263 | 1, 171, 331, 483 |

The finite example $145361=4495+12341+18424+47905+62196$ and $7\cdot145361=47905+121485+176851+287980+383306$ shares the row 47,905. It illustrates sharing; the asymptotic conclusion prescribes its own interval for $z$.

## Why sevenfold scaling cannot simply reuse the same five indices

**PROVED.** For any $s\ge1$, let $H(x)=\sum_{i=1}^s F(x_i)$. If a rational affine operation satisfies $H(Mx+b)=cH(x)+e$ for every sufficiently large independent integer tuple, with $c\ne0$, then $M$ is a signed common scalar permutation with scalar $+1$ or $-1$, $b=0$, $e=0$, and $c$ equals that scalar. Indeed the identity holds as a polynomial on a Zariski dense grid. Taking the highest degree and forming the determinant of its Hessian gives
$$
 (\det M)^2\prod_i(Mx)_i=c^s\prod_i x_i.
$$
Thus $M$ is invertible and factorization forces its rows to be coordinate multiples. Each multiplier has the same rational cube $c$ and hence is the same $a$. The quadratic part forces each $b_i=0$, and the linear part gives $a=c=a^3$. A positive coordinatewise operation valid on the full orthant has $a=1$. This leaves piecewise, nonlinear or specially constrained $p,7p$ constructions open. Ordinary cubes alone would allow cubical dilations; the linear term of a tetrahedral number removes those.

**Finite replay.** Run `python3 -B five_check.py` in this directory. The checker verifies the exact orthogonality input on small prime powers and the double-difference identity, and finds a concrete simultaneous prime-lane example. The asymptotic proof does not depend on extrapolating this computation.
