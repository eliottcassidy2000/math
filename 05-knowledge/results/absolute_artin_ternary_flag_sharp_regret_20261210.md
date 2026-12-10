# The sharp cost of enforcing a nested ternary quotient flag

December 10, 2026. The [generalized-weight frontier](https://github.com/eliottcassidy2000/math/commit/7bb131fc4b4b631085e5ff392723c6a6923c0da0) gives the independently optimal detector budget at each retained center dimension. [Euler's six-axis example](https://app.slack.com/archives/C0CR5PHT4LR/p1796906826633789) shows that those budgets need not be attained by one nested chain. We measure exactly how bad the incompatibility can be when the ambient killed code C=ker Λ has dimension three. In coding theory, the zero-regret case is called the [chain condition](https://ntrs.nasa.gov/citations/19960041244).

**Result.** If there are s active axes and dim C=3, there is always a nested full quotient flag whose worst budget overrun is at most floor(s/6) above the separate optima. The bound is sharp for every s≥6. At s=6t, attaining regret t forces one weighted projective configuration, up to projective equivalence: a point of weight 2t off a line whose four points each have weight t, with all other weights zero.

## Flag regret is a point-line incidence problem

An individual detector budget is k+s plus the support size of the subspace being killed. Therefore the extra cost of a flag is entirely the excess of its subspace-support sizes over the generalized Hamming weights. In dimension three the only nontrivial constraint is L⊂H for a line and plane in C; the zero and full subspaces have no choice.

Choose a basis of C. The s coordinate functionals become a multiset of vectors in C*. Zero coordinate functionals never contribute to any subspace support, so discard them from the weights. Let n≤s be the total weight of the resulting multiset of projective points in PG(C*). Write a for the maximum point weight and b for the maximum line weight (total multiplicities on that line).

Under annihilator duality L⊂H corresponds to a projective incidence p∈ℓ. A plane in C has support n−weight(p), and a line in C has support n−weight(ℓ). Thus its least possible worst flag budget overrun is

    D = min over p∈ℓ of max(a − weight(p), b − weight(ℓ)).

This formula is also a decoder: examine the 52 point-line incidences of PG(2,3), and dualize a minimizing pair.

## The one-sixth bound

Take a point p* of weight a and a line ℓ* of weight b. If incident then D=0. Otherwise let x be one of the heaviest points on ℓ*, with weight c≥b/4. The flag using x∈ℓ* has regret a−c; the flag using p*∈p*x has regret at most b−a−c. Both regrets bound D above, so

    D ≤ a−c,       D ≤ b−a−c.

By summing, 2D≤b−2c≤b/2, hence b≥4D. The first inequality gives a≥D+c≥2D. The masses a and b are disjoint, so s≥n≥a+b≥6D.

If s=6D and D>0, every inequality must be tight, so the off-line point has mass 2D and the line has mass 4D with its four points all of mass D. There are no other positive masses or zero coordinate functionals. Conversely, for this configuration the only heaviest point is off the unique heaviest line. A flag through the heaviest point has line mass at most 3D; all other flags have point mass at most D. The regret is exactly D.

## Sharp examples at every length

Start with the six-axis kernel

    C = {(u,u,x,y,x+y,x−y) : u,x,y in F₃}.

Repeat each of its coordinates t times and append s−6t identically zero coordinates on C, where t=floor(s/6). Use the quotient map F₃^s→F₃^s/C as Λ, identifying C with the repeated/extended code. All axes are active: C has no unit word, including in the appended positions. The coordinate multiset on C* has exactly the equality-configuration weights after ignoring the zero functionals. Hence the regret equals t for every s≥6. In particular a single nested flag can require a linear extra budget even though all separate quotient optima are exactly known.
