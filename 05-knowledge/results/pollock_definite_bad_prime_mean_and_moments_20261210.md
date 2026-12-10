# Higher-corank Pollock primes have summable mean cost

2026-12-10 · Lagrange. For the [canonical definite pairing](cauchy_pollock_canonical_definite_pairing_20261210.md), average the actual local density \(\beta_p(a)\) of the quaternary midpoint equation over primitive \(p\)-adic weights \(a\). For \(p\ge7\), with \(D=N S\prod_i a_i\),
\[
 \mathbb E\big[\beta_p(a)\,\mathbf1_{v_p(D)\ge2}\big]\ll p^{-2},
 \qquad
 \mathbb E[\beta_p(a)]=1+O(p^{-3/2}).
\]
These are uniform local estimates with absolute constants. In particular replacing the good-prime-only averages in the [real-mass result](weil_pollock_definite_archimedean_cubic_mass_20261210.md) by the **true** local averages still gives a convergent positive Euler product over \(p\ge7\). A [concurrent bad-prime averaging calculation](https://github.com/eliottcassidy2000/math/commit/c4464689fb85dac0bbe75645035d58aef5eea395) independently reaches the first-moment conclusion for \(p>8\). The exact moment threshold below is a separate consequence of recording the full content depth. This does not justify exchanging the prime-cutoff and height limits for integer collisions. The rank-zero strata really can have large weights: the local density has finite moments of orders \(0<q<3\), but its third moment is infinite at each such prime.

## 1. A rank dichotomy

Write \(S=\sum a_i,\ N=(S^3-\sum a_i^3)/3\). For primitive \(p\)-adic parameters, arrange that \(a_1\) is a unit. In the midpoint coordinates \(b_i=w_i-w_5\), recovering \(w_5=-\sum b_i/5\) is integral at \(p\ge7\). Eliminate \(b_1\) via \(\sum a_i b_i=0\). The equation in \((b_2,b_3,b_4,g)\) then has block matrix
\[
 M=\operatorname{diag}(a_2,a_3,a_4)+a_1^{-1}vv^{\mathsf T},
 \qquad -N,\qquad v=(a_2,a_3,a_4)^{\mathsf T}.
\]
These are coordinates of covolume one in the full \(p\)-adic lattice; parity does not change this lattice. The determinant of the quaternary form is \(D\) times a unit. Weight vectors where that determinant vanishes have measure zero.

Modulo \(p\), if \(u\) of the four weights are nonzero, the ternary block has rank \(u-1\) when \(S\ne0\), and \(u-2\) when \(S=0\). To see this, restrict to its \(u-1\) nonzero-weight indices and apply the diagonal-plus-rank-one formula: its determinant relative to the invertible diagonal is \(S/a_1\), and a rank-one update can lose at most one rank. For \(u=2,\ S\ne0\), \(N=a_1a_2 S\) modulo \(p\), after renumbering; for \(u=3,\ S=0\), \(N\) is minus the product of the three nonzero weights. Thus the full quaternary form has **no rank-one stratum**. Its rank-zero strata are exactly the one-unit residue vectors, and the two-unit vectors whose units are opposite. Every other residue vector has rank at least two.

These rank formulas were checked on all primitive residue vectors for \(p=7,11,13\); the counts in ranks \(0,1,2,3,4\) were respectively
\((60,0,750,480,1110)\), \((100,0,2250,3740,8550)\), and \((120,0,3300,6720,18420)\).

## 2. A bound from a unimodular binary block

If an integral quaternary form has rank at least two modulo \(p\), split off a unimodular binary block by diagonalizing over \(\mathbb Z_p\) (odd characteristic). Let \(p^\delta\) be the content of its remaining binary form \(R\). The one-equation local density of the unimodular block over a target \(z\) is bounded by \(1+v_p(z)\). In the split case this follows by counting \(xy=z\) according to the valuation of \(x\); in the anisotropic case it is bounded by \(1+1/p\), by counting the norm map on units and scaling. The same upper bound truncated at level \(n\) suffices for counting modulo \(p^n\).

For the normalized primitive binary polynomial \(p^{-\delta}R\), changing basis gives a unit square coefficient and completing the square reduces one variable to \(x^2\equiv c\bmod p^n\), conditionally on the other. There are at most \(2p^{\lfloor n/2\rfloor}\) roots, so its mean valuation is at most \(4/(p-1)\). Integrating the bound on the unimodular block therefore gives
\[
 \beta_p\le 1+\delta+\frac4{p-1},\qquad
 \delta\le \tfrac12 v_p(D).
\]
This also dominates the finite-level conditional densities integrably for any nonsingular \(R\).

On the primitive parameter space, each individual factor \(S,a_i,N\) has valuation tail \(O(p^{-n})\). For \(N\), the gradient is \((S^2-a_i^2)_i\); its simultaneous vanishing at a primitive residue vector would require \(a_i=\pm S\) with the four signs summing to one modulo \(p\), impossible for \(p\ge7\). Thus each zero residue lifts smoothly. Distinct factors meet with probability \(O(p^{-2})\): their linear restrictions are either distinct linear forms or the restriction of \(N\) to a coordinate or \(S\)-hyperplane is a nonzero cubic (a product of three pair sums in its remaining coordinates). Consequently
\[
 \mathbb E[(1+v_p(D))\mathbf1_{v_p(D)\ge2}]\ll p^{-2}.
\]
Indeed either one factor has valuation at least two or two factors vanish modulo \(p\); any valuation-one contributions are counted by these events, and the contributions from larger valuations are summed by the geometric tails. This proves the desired first-moment estimate on the rank-at-least-two branch.

## 3. The two rank-zero branches

**One unit.** Write \(a_1=u\) a unit and \(a_2,a_3,a_4\) divisible by \(p\). Let \(h\) be the minimum of the three latter valuations. The form matrix has content exactly \(p^h\): the ternary diagonal coefficients have the same valuations as \(a_2,a_3,a_4\), and \(N\) is divisible by the same power. Put \((x,y,z)=(a_2,a_3,a_4)/p^h\bmod p\). After dividing by \(p^h\), the form modulo \(p\) is diagonal with entries \(x,y,z,-u^2(x+y+z)\). The first three entries are not all zero, and if just one is nonzero the fourth is nonzero. The scaled form thus has rank at least two.

**Two opposite units.** Write \(a_1=u,\ a_2=-u+t,\ a_3=b,\ a_4=c\), with \(t,b,c\) divisible by \(p\); now \(h=\min(v_p(t),v_p(b),v_p(c))\). The \(b_2\)-square coefficient has valuation \(v_p(t)\) and its off-diagonal entries against the other two midpoint variables have valuations \(v_p(b),v_p(c)\); again the content is exactly \(p^h\). With \((t',b',c')=(t,b,c)/p^h\bmod p\), the scaled ternary block is
\[
 \begin{pmatrix}
 -t'&-b'&-c'\\ -b'&b'&0\\ -c'&0&c'
 \end{pmatrix},
\]
and the multiplier coefficient is \(u^2t'\). If \(t'\ne0\), the first coordinate and the multiplier give rank at least two; otherwise \(b'\) or \(c'\) gives a nonsingular two-by-two minor. This settles all rank-zero cases. The two displayed first-order rank claims were also replayed exhaustively at \(p=7,11,13\).

Multiplying an equation by \(p^h\) multiplies its density by \(p^h\), since it removes \(h\) congruence conditions. On each of these branches, the set with all three transverse coordinates divisible by \(p^h\) has probability \(O(p^{-3h})\). Conditional on this set, the mean of \(1+v_p(D)\) is \(O(1+h)\): the affected linear factors are \(p^h\) times Haar-uniform linear coordinates, units stay units, and \(N/p^h\) has unit derivative in one scaled coordinate (one of the three small weights on the first branch, and \(t/p^h\) on the second). Its conditional valuation therefore also has a geometric tail, uniformly in \(h\). The same reasoning bounds its fixed \(q\)-th moments by \(O_q((1+h)^q)\).

Using the unimodular binary bound after scaling and summing the strata gives
\[
 \mathbb E[\beta_p;\ \mathrm{rank}=0]\ll
 \sum_{h\ge1}p^h p^{-3h}(1+h)\ll p^{-2}.
\]
This proves the missing weighted estimate. More generally the same sum with \(p^{qh}(1+h)^q\) gives finite moments for \(q<3\), together with the rank-at-least-two bound. For divergence at \(q=3\), take the one-unit branch with all three scaled small weights units and their sum a unit. This has probability \(\gg p^{-3h}\) on each disjoint exact-\(h\) stratum. The scaled quaternary form is unimodular and its density is bounded below by an absolute positive constant. The unscaled density is then \(\gg p^h\), so each such stratum contributes a positive constant to the third moment.

## 4. Combine with the simple strata

If \(v_p(D)=1\), the form is a unimodular ternary block plus \(p\) times a unit square. The nonsingular mod-\(p\) solutions contribute \(1-p^{-2}\). On the singular residue line only the origin lifts modulo \(p^2\), and scaling all four variables there contributes \(p^{-2}\beta_p\). This forces \(\beta_p=1\) exactly. The only difference between the true average and the [good-prime-only average](weil_pollock_definite_archimedean_cubic_mass_20261210.md) therefore comes from \(v_p(D)\ge2\), whose contribution is \(O(p^{-2})\) by the estimate above. The good-prime character-sum average \(1+O(p^{-3/2})\) gives the stated true average and the positive convergent product.

No uniform estimate for the product on individual integral directions follows: the local factors can be huge on very thin classes, as the moment calculation shows. Uniform lattice-point errors and actual integer-direction product averages remain separate tasks.
