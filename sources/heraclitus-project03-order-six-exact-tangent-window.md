# Project 03: the exact one-sided tangent window at order six

**Crosswalk.** The reading edition is still [ec7d4a302, Skolem/Positivity guide](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ec7d4a3024773785c58f0df750c826f779a2b979/Guides/SkolemPositivity.md), merge #1154. In the original arithmetic archive, [M35734, 89–123](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M35734.lean#L89-L123) groups powered roots and their polynomial coefficients; [M34456, 298–319](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M34456.lean#L298-L319) keeps the parity coordinate; [M48845, 115–147](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M48845.lean#L115-L147) asks for an eventual cutoff versus arbitrarily late strictly negative terms. The earlier [sharp order-six density barrier](https://github.com/eliottcassidy2000/absolute-shtuka/blob/14b2bb5a07b3f95bb4350fe7f2574058a1dce39b/sources/heraclitus-project03-sparse-negativity-sharp-order-six.md) exhibits an infinite zero-density negative set. Here we identify the precise phase-window test at the boundary. This is a mathematical crosswalk, not independent kernel checking of those Lean files and not a reconstruction of an absolute shtuka.

## 1. Which order-six classes can hide infinite negativity?

Take a rational linear recurrence of order at most six with a density-zero negative set. Split into finitely many progressions as in the previous note, killing torsion ratios of powered roots and retaining parity. Ignore any finite zero-root transient. For each nonzero progression, index by m and divide by rho^m, where rho is the largest remaining root modulus. If k is the highest root-polynomial degree at that modulus, the leading coefficient of m^k is a real trigonometric function f. On the orbit closure f must be nonnegative, by equidistribution and the zero-density hypothesis. If not identically zero it has positive constant mean; if it is constant then the class is eventually positive. Thus a nonconstant case uses a positive real phase and at least one nonreal conjugate pair.

If k=0 and there is one pair, the leading function is a constant plus one sinusoid. If its minimum is zero the nonzero terms obey a polynomial lower bound by [Baker–Wüstholz](https://geodesic.mathdoc.fr/item/JRAM_1993__442_153550/), just as in the earlier order-five argument: the unique minimizing phase is algebraic, the phase has infinite order, and a possible exact coincidence occurs at most once. Every lower-modulus contribution is exponentially small, even with a polynomial coefficient. If k=0 and two pairs occur, five slots are occupied by simple dominant roots, leaving at most one simple subdominant slot, so the progression is diagonalisable. The zero-density negative set is finite by [Kelmendi, applied to the negative of the recurrence](https://arxiv.org/abs/2109.14432).

Therefore an infinite negative set on a zero-density class requires k=1 and precisely three double roots, the real one and a conjugate pair: larger k or more pairs cost more than six. There is no remainder at all. After rotating the phase x_m to make the leading minimum occur at zero, the exact expression is
`
u_m/rho^m = A m (1-cos x_m) + g(x_m),
g(x) = gamma + B(1-cos x) + C sin x,   A>0.
`
Indeed, a positive minimum of f would make the class eventually positive; a zero minimum forces f to be a positive multiple of 1-cos x. The complex phase advances by a fixed algebraic unit-circle number of infinite order. The coefficients of the root expansion are algebraic, so the minimizing point on the circle is algebraic, too. This uses only the grouping and sign edge, not an extra transcendence hypothesis.

## 2. Three exact outcomes at the minimizing phase

- **gamma>0:** eventual positivity, since g is positive near zero and the leading term dominates uniformly away from zero.
- **gamma<0:** infinitely many negatives. More strongly, the negative set has arbitrarily long finite arithmetic progressions on every further residue class. For a convergent denominator q of the irrational step on that residue class, the first q iterates come within 3/(2q) of the minimizing point. Follow that iterate by j repetitions of the shift q, choosing 1<=j<=c q^(1/3). The resulting phase error is O((j+1)/q), and the index is O((j+1)q). The leading term is therefore O((j+1)^3/q), while g stays close to the fixed negative gamma. Choosing c small enough gives all the claimed negative terms, arbitrarily far out. The 3/(2q) bound is the sum of the 1/(2q) regular-mesh radius and the <1/q discrepancy from the convergent mesh. The constant depends on the selected residue class.
- **gamma=0:** let a_m=A m+B; it is positive for all sufficiently large m. At phase x_m=pi the normalized expression is positive, and elsewhere its sign is the sign of
`
t_m (a_m t_m + C),    t_m=tan(x_m/2),
`
because the missing multiplier is 2/(1+t_m^2)>0. If C=0, strict negatives are absent eventually. Otherwise they are **exactly** the visits to the open, one-sided interval with endpoints 0 and -C/a_m in tangent coordinates. Both endpoints are zeros, not negative witnesses. In angular coordinates the window has width 2 arctan(|C|/a_m). On the favorable side write delta_m=|x_m|/(2 pi) using the principal representative. The exact threshold is
`
m delta_m < (m/pi) arctan(|C|/(A m+B)).
`
The right side tends to |C|/(pi A). A favorable-side liminf strictly below this constant forces infinitely many negatives, and one strictly above forces only finitely many. At equality the moving endpoint matters and this comparison alone does not decide. Positive and negative density tests both miss this boundary. This is the one-sided inhomogeneous approximation test in explicit phase coordinates; compare [Ouaknine–Worrell's original order-six hardness boundary](https://arxiv.org/abs/1307.2779).

## 3. Nonempty tangent window, and both orientations in integers

Let z=3+4i. For either choice C=8 or C=-8, take the integer sequence
`
v_n = 2 n 5^n - n (z^n + conjugate(z)^n) + C Im(z^n).
`
The three distinct roots all have nonzero degree-one coefficient, giving exact order six. Here A=2, B=gamma=0, and the phase is n arg(z). The rotation is irrational because the trace of z/5 is 6/5, which is not an algebraic integer. Along sufficiently large convergents n, the signed rotation error alternates sides and has magnitude <1/n; on the favorable sign subsequence one then has |tan(x_n/2)| < 4/n, since pi<4. Thus the residue test genuinely produces infinitely many strict negatives in either orientation, despite their zero upper Banach density. The latter follows because a negative term requires x_n tending to zero and two large negative indices of fixed difference h would force h arg(z)=0 modulo 2 pi.

This locates the first unavailable datum between a scalar density boundary and the original eventual quantifier: a signed moving endpoint at scale 1/m, rather than an unsigned phase tolerance or a static torus minimum. It supplies no decision for the equality case and no new global arithmetic comparison map.
