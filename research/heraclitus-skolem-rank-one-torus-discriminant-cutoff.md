# Rank-one Skolem torus cutoffs via a one-variable discriminant

**Source ledger.** The public [MIT verification index](https://math.mit.edu/~drew/alpoge-anon-claude/index.html) lists Skolem Positivity under Project 03. On the [reading edition at ec7d4a3, guide lines 717–728](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ec7d4a3024773785c58f0df750c826f779a2b979/Guides/SkolemPositivity.md#L717-L728), the stable-class proof first applies the generic root-bound theorem to the concrete Laurent form, then uses nonvanishing to propagate eventual nonnegativity down the whole real tail. The original [M34456, lines 445–495](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M34456.lean#L445-L495) establishes the real-valued form, its signed comparison with the dominant part, and eventual torus nonnegativity from stability. Original [M15772, theorem w285871](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M15772.lean#L193-L263) is [torus_nonneg_of_eliminant_ne_zero in the reading edition](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ec7d4a3024773785c58f0df750c826f779a2b979/Edition/P/Roth/T/TorusMinimumEliminationPolynomial.lean#L198-L268). Its important interface is a compact continuous minimum together with a polynomial in its value. It removes the identically present zero-value factor before using nonvanishing; it does **not** assume the minimum never vanishes. The [generic height/degree envelope](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ec7d4a3024773785c58f0df750c826f779a2b979/Edition/P/Roth/T/TorusEliminationNonvanishing.lean#L15-L42) is a separate step.

**New specialized certificate (ordinary mathematical proof, not a Lean patch).** Suppose the Laurent form on one fixed parity and residue is real on the unit torus and all its nonconstant harmonics, after collecting duplicate exponents and deleting zero coefficient polynomials, lie in one cyclic subgroup of the exponent lattice. Use a generator of *their actual subgroup*, not necessarily ambient primitive. If it is v, set w=z^v. This map onto the circle is surjective by varying any coordinate on which v is nonzero; evaluation along the named orbit is obtained by applying the same character to its point. Consequently the full-torus minimum and the marked orbit values are preserved, including when the ambient torus has redundant directions. Using the actual subgroup divides out a common harmonic gcd. No density assertion about a smaller orbit is needed for this replacement.

Write the resulting form as
$$
 F(X,w)=\sum_{j=-D}^{D} a_j(X)w^j
$$
with coefficients in the embedded number field of the original class, degrees at most E, and D≥1. Reality on the circle gives a_{-j}=\overline{a_j} under the embedding, by uniqueness of Fourier coefficients at every real X. Both extremes are therefore nonzero as polynomials. Form
$$
 P(X,Y,w)=w^D(F(X,w)-Y),\qquad
 B(X,Y)=\operatorname{disc}_w P.
$$

1. **B is not identically zero.** Over an algebraic closure of K(X), any repeated root of P over the rational-function field with Y indeterminate is nonzero (the constant term a_{-D} does not vanish). At a repeated root, the relation P=0 and the derivative equation imply w^(D+1)∂F/∂w=0. This is a nonzero polynomial in w with coefficients in K(X), independent of Y. Thus w is algebraic over K(X), whereas Y=F(X,w) would be transcendental. This is impossible.
2. **The discriminant catches the minimum even at specialization.** If μ(x) is the circle minimum and w₀ a minimizer, parameterize the circle by angle. Vanishing of the angular derivative at w₀ gives i w₀ F_w(x,w₀)=0, because F is already real on the circle. Thus P(x,μ(x),w₀) and its derivative vanish. The fixed-degree discriminant vanishes even when the leading coefficient specializes to zero: the universal discriminant vanishes on every polynomial of that degree bound with a repeated finite root. For example, factor (w−w₀)^2, vary the remaining factor by a highest-degree monomial, and specialize the resulting ordinary degree-2D discriminant identity.
3. **Remove persistent zeros before taking roots.** Write B=Y^q B₁ with q maximal and let b(X)=B₁(X,0)≠0. The discriminant of a degree-2D polynomial has total coefficient degree 4D−2, so deg_X b≤(4D−2)E. At every real x with μ(x)≠0, B₁(x,μ(x))=0. On any real interval on which b is nonzero, the zero set of μ is relatively closed by continuity and relatively open: a sequence of nonzero minima approaching a zero minimum would force B₁(x,0)=0. Thus μ is either identically zero or has constant strict sign on that interval. If F is eventually nonnegative, every point beyond the largest real zero of b (or any certified root bound for b) has μ≥0. If there are no nonconstant harmonics, simply use the nonzero constant-in-w coefficient polynomial or 1 in the identically zero case.

The output is a coefficient-adaptive stop polynomial over the original field. For one harmonic pair (D=1), its possible degree is at most 2E and the discriminant is (a₀−Y)^2−4a₁a_{−1}; equivalently the minimum is a₀−2|a₁|. Stripping matters: for F(X,w)=X(2+w+w^{-1}), the discriminant is Y(Y−4X). The cutoff still detects X=0 even though the nonnegative half-line has minimum identically zero.

## Two harmonics: exact replay and spurious roots

Take F=x+w+w^{-1}−w²−w^{-2}. The discriminant is (x−Y)(x−Y−4)(4x−4Y+9)^2. The maximum real root of b is 4. Indeed with u=Re w the form is x+2+2u−4u², a concave quadratic on [−1,1] with minimum x−4. The real roots 0 and −9/4 concern other stationary values, and are not sign boundaries of the minimum.

~~~python
import sympy as s
x,y,w = s.symbols('x y w')
P = -w**4+w**3+(x-y)*w**2+w-1
assert s.expand(s.discriminant(P,w)-(x-y)*(x-y-4)*(4*x-4*y+9)**2)==0
Q = x*w**2+(2*x-y)*w+x
assert s.expand(s.discriminant(Q,w)-y*(y-4*x))==0
~~~

The source's eventual-stability input, signed comparison with the actual recurrence, and higher-rank elimination are unchanged. This does not give a uniform bound without controlling the collected harmonic width and coefficient heights, does not claim a stronger general recurrence theorem, and supplies no missing global shtuka transport.
