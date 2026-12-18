# A rational-direction spike at the primorial lattice cusp

Let N be the primorial through y and choose a cyclic index-N lattice uniformly in Z². Condition on its Euclidean first minimum being at most R, where R→∞, R≤y, and R²<N. There is then a unique direction modulo sign. The [scalar Dickman cusp law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c7d5b384018bb9b921b390242d7f58528f2cd55e/sources/cyclic-lattice-primorial-dickman-cusp.md) gives the event's probability. The conditional direction tends to uniform angle, but at angular resolution 1/log R a fixed rational direction retains a visible spike.

Precisely, let I_R be an interval of angles modulo π whose endpoints converge to θ. If θ is the direction of a primitive integer vector v, define J_R=1 when θ belongs to I_R and 0 otherwise, respecting the chosen endpoint convention. For irrational θ set J_R=0 and omit the vector term. Then

$$
\Pr(\arg L_{\rm short}\in I_R\mid \lambda_1\le R)
 = \frac{|I_R|}{\pi}
   + J_R\frac{\pi}{6\,\|v\|^2\log R}
   + o(1/\log R).
$$

In particular the shortest direction has an exact atom at each fixed rational line, of mass asymptotic to π/(6||v||² log R), despite the weak uniform angular limit. A window of length c/log R about the horizontal axis has scaled mass c/π+π/6; the corresponding window about a fixed irrational line has only c/π.

## Proof

Put C_y=∏_(p≤y)(1+1/p)^(-1). For a fixed primitive ambient direction, the distribution of its *actual* least lattice multiplier d is C_y d/N on squarefree d|N. This is the de-biased version of the [exact cusp identity](https://github.com/eliottcassidy2000/abstract-structures/blob/79c981391daa0dbfa9c942c4b8d541827fac9fd0/abstract-concepts/cyclic-lattice-short-vector-exact-cusp-law.md): under the biased law the mass is C_y/d, and one multiplies it by d²/N. Since R≤y, every squarefree d≤R is allowed. Below the determinant threshold, directions never double count. Thus the joint angular mass, multiplied by N/(C_y R²), is

    Σ_(d≤R) μ²(d)/d · f_I(R/d),

where f_I(T) counts primitive directions in the disk and sector, divided by T². A sector of angular length ω modulo π has Euclidean area ω T² in the full circle, divided by two for unoriented directions. The elementary lattice boundary error is O(T+1) uniformly over sectors (each has at most two radial sides and a circular arc). Möbius inversion therefore gives, uniformly for T≥1,

    f_I(T) = ω/(2ζ(2)) + O(log(2T)/T).

For the full circle modulo sign this yields the normalizing mass

    π/(2ζ(2)²) · log R + O(1)

using squarefree harmonic summation and Σ_(d≤R) log(2R/d)/R = O(1).

For the shrinking-sector numerator, first hold K>||v|| fixed (any K>1 in the irrational case). At d≤R/K use the sector estimate: total error is O((1+log K)/K), uniformly in I_R. The main term is ω/(2ζ(2)²)·log(R/K)+O(ω). At d>R/K the ambient disk radius is less than K, so after R is large enough its only possible direction inside I_R is θ itself. There are finitely many primitive directions in that disk; all others have a positive angular gap from θ. The additional normalized contribution is zero when J_R=0 and otherwise

    (1/R²) Σ_(R/K<d≤R/||v||) μ²(d)d
      → (||v||^(-2)−K^(-2))/(2ζ(2)).

This uses partial summation of the elementary squarefree count. First send R to infinity, then K to infinity; ω log K vanishes in the first limit. Thus the numerator is ω log R/(2ζ(2)²)+J_R/(2ζ(2)||v||²)+o(1). Dividing by the full mass and using ζ(2)=π²/6 proves the formula.

## The coarse joint law

The same calculation with the multiplier restricted to d≤R^u shows that log d/log R tends to Uniform[0,1] in this subcritical range, jointly and independently of uniform direction and the normalized short-vector radius. The radius has CDF s² on 0≤s≤1: fix s and apply the disk count with radius sR, with the harmonic upper cutoff min(sR,R^u). The logarithmic mass fraction then tends to u, and the area adds s². This independence concerns fixed windows; the rational spike explains why it does not extend as a uniform relative law for arbitrarily shrinking sectors.

The direction is the primitive **ambient** line, not a chosen basis of the index lattice. Keeping this mark before reducing modulo sign is analogous to keeping the [named boundary of a quartet](https://github.com/eliottcassidy2000/absolute-shtuka/blob/38558c50739781773897e9eac3f633936712e137/sources/split-witt-six-mark-balanced-scalar-quartet-distance.md) rather than only its aggregate distance. No claim about a prescribed basis congruence or global arithmetic gluing follows.
