# Sharp unmarked sizes for split higher quadratic repair

Let s be odd, K=F_(s²), and σ(x)=x^s. A projectively stable bank of at least three sites has a repair multiplier m if it has a σ-fixed chart after passing to the containing field F_(s^(2m)). Let d=2^a≥2. Then:

- Every bank whose **minimum** repair multiplier is d has at least **2d+1** sites. If d=2 this recovers [the first pentagon obstruction](https://github.com/eliottcassidy2000/math/blob/496c900f7a24a3720f330e9fab0f66852f6baffa/research/pgl2_quadratic_frobenius_first_chart_obstruction_odd_five_even_eight_20261214.md).
- If d divides s−1, the bound **2d+1 is sharp for every odd s**. In particular fourfold repair first occurs at 9 sites, and eightfold repair at 17 sites, whenever the corresponding split order is available. This is one site smaller than the [two-ordered-mark size](https://github.com/eliottcassidy2000/math/blob/87cac329f2e02dcc7e9de06412859dfaa7fd3da2/research/ramanujan_two_mark_projective_descent_norm_and_exact_repair_fields.md).
- If d≥4 does not divide s−1, any such bank has at least **4d** sites, and d must divide s+1. Attainment on that nonsplit side is not asserted here.

## A lone long cycle is insufficient unless one retains exactly one eigenpoint

Use the [lift-order repair criterion](https://github.com/eliottcassidy2000/math/blob/b91f77187818926f6139394558a56a9a34026144/research/hardy_projective_descent_exact_repair_degree_F25_20261214.md): a stabilizing semilinear lift T=gσ repairs exactly on the containing extensions on which the order of its norm T² divides the relative degree. For necessity, the projective part of the repairing lift can be recovered over K from its action on three bank points. For sufficiency, scalar normalization by the finite-field norm followed by semilinear fixed-basis descent applies. Taking odd powers of T keeps the same Galois coset and removes the odd factor of its norm order. Hence if the minimum repair multiplier is d, take a stabilizing lift with norm order exactly d.

The norm h=T² is semisimple. Outside its at most two eigenpoints every T-cycle has length 2d: h has cycle length d there, and d is even. At least one long cycle is necessary. If there is just one, normalize its initial point to 1 and its h-eigenpoints to 0,∞ whenever they are rational over K. Then T is a scalar times σ or a scalar times inversion composed with σ, and the long cycle is H∪aH where H is the cyclic subgroup of order d. Inversion x↦a/x preserves that union and swaps the eigenpoints. If zero or both eigenpoints belong to the bank, composing it with T yields σ or inversion composed with σ, an involution. Thus an obstruction with a single long cycle needs exactly one included eigenpoint, which must be fixed by T. This implies d|s−1. At d=2 the possible subtlety of nonrational eigenpoints is harmless: the separate [four-set lift theorem](https://github.com/eliottcassidy2000/math/blob/68da0518791d2e7eef270505787d0f308e565239/research/pgl2_all_frobenius_fourset_orbit_cycles_and_small_exceptions_20261214.md#stable-four-set-classes-always-have-stable-charts) covers a single 4-cycle without any rational eigenpoint. At d≥4 the eigenvalue ratio ζ has order d; the commuting semilinear lift gives ζ^s=ζ or ζ^-1, so ζ∈K. A ratio different from ±1 in K forces both eigenlines rational over K (otherwise conjugating over K would invert it). The nonsplit case therefore means exactly that T exchanges the two eigenpoints, and a single long cycle cannot obstruct.

## An unmarked construction with a provably intrinsic infinity

Assume d≥4 divides s−1. Choose ζ∈F_s^* of order d and a∈K^* with norm ζ. Write H=⟨ζ⟩ and b=a^d. Then
$$
 X=\{\infty\}\cup H\cup aH,\qquad T(x)=a x^s
$$
is a stable bank, and T²(x)=ζx has order d. The two cosets are distinct: if a were in H its norm would be a², of order at most d/2. Among all such a, the number of distinct b values is (s+1)/2, because a varies in a norm coset and gcd(d,s+1)=2.

We will exclude at most five b values and prove that all remaining banks have linear stabilizer exactly H. First exclude b=−1, since that lets a scaling exchange the two cosets. A stabilizer fixing infinity is affine and its finite points have mean zero (characteristic is odd and 2d is invertible), so it is a scaling and belongs to H.

To rule out a stabilizer moving infinity to a finite point w, scale by H and assume w=1 or w=a. Start with w=1. In the coordinate y=1/(x−1), the remaining 2d points, including the old infinity, have root polynomial proportional to
$$
 y^{2d+1}( (1+1/y)^d-1)( (1+1/y)^d-b).
$$
If an automorphism sent infinity to 1, these roots would be an affine image of the old finite set, since composition with this new coordinate takes infinity back to infinity. Their monic polynomial would then have the form ((y−c)^d−u)((y−c)^d−v). In particular its highest two non-leading coefficients f₁,f₂ must satisfy
$$
 f_2=\frac{2d-1}{4d}f_1^2
$$
(the first centered moment of order two vanishes). From the displayed root polynomial, with z=(1−b)^−1, those coefficients are
$$
 f_1=\frac{d-1}2+dz,\qquad
 f_2=\frac{\binom d3}{d}+d(d-1)z.
$$
The first identity uses binom(2d,2)−2binom(d,2)=d² and the second uses binom(2d,3)−2binom(d,3)=d²(d−1). The integer binomial is evaluated before reducing, so characteristic three is allowed. The necessary relation is a nonzero quadratic in z if 2d−1 is nonzero in the field; otherwise its left side is linear with nonzero slope d(d−1). At most two b values can therefore allow the move to the first coset. Rescaling w=a to 1 replaces b by b^−1, so the other coset costs at most two more exclusions. Together with b=−1 this gives the promised five-value bound with no scan of projectivities.

For s≥11 there is at least one admissible b. All stabilizing lifts are now the set H T. Since H is over F_s it commutes with T, and (ζ^iT)²=ζ^(2i+1) has order d for every i. Thus the fixing chart first appears at relative degree d, with no smaller norm hidden by forgetting the eigenpoint mark.

The small remaining fields are s=5 with d=4 and s=9 with d=4 or 8. Explicit choices have stabilizer H, checked by sending one ordered triple to every possible ordered target in X and comparing the full set:
- over F₅[z]/(z²−3), d=4 use a=1+z;
- over F₃[z]/(z⁴+z−1), d=4 use a=z², and d=8 use a=z.

These are the same size-optimal construction, with a finite stability check instead of the generic moment test. At d=2 the five-point theorem handles all split fields without any small-field qualification.

For the smallest case d=2, the single-cycle criterion also shows **every stable six-set over odd quadratic fields descends**: one long cycle would have to include both eigenpoints, which the compensating inversion handles, and a longer cycle cannot fit. Stable size-seven classes also descend by the same size argument. The size-five obstruction is therefore genuinely isolated before the two-long-cycle layer. None of these results is a claim about arbitrary extension degree or a global absolute shtuka.

## Exact number of size-optimal split banks

Hardy's [two-subline rigidity proof](https://github.com/eliottcassidy2000/math/blob/565fab49f1af5d0137a8adb19b9ee835d8e7caa4/research/hardy_odd_quadratic_projective_exact_repair_spectrum_20261214.md) lets one count all the minimal banks, not merely exhibit one. For every power of two d≥4 dividing s−1 there are exactly
$$
 \frac{s-1}{4}
$$
projective classes with minimum repair multiplier d at the sharp size 2d+1. Remarkably this number is independent of d in the split lane.

The lower-bound geometry already shows that any minimal bank has the normalized form X=H∪aH∪{∞}. Its stable return has norm a primitive generator of H. Multiplying the return by a scaling in H multiplies the norm by a square in H, so fix a single primitive ζ and assume N(a)=ζ without losing any bank. There are s+1 choices of a. Exactly two are bad:
- a rational parameter solves a²=ζ. Its whole bank already lies in the rational chart.
- a trace-zero parameter with a²=−ζ yields a scaling by a that exchanges H and aH, and composing this scaling's inverse with the return gives pure Frobenius.

Since d≥4 divides s−1, −1 is a square in F_s. If ζ is a square the first equation has two rational roots and the trace-zero equation has none. If ζ is a nonsquare the first has no rational roots and the second has two nonrational roots with conjugates −a. These are exactly the cases where either a is rational or a² belongs to H: in the latter case a² is rational, so a^s=±a. For every remaining parameter the two distinct rational sublines F_s∪{∞} and aF_s∪{∞} are intrinsic: each meets the bank in d+1≥5 points, while any other rational subline meets each in at most two (a subline is determined by three of its points). Their common points are 0 and ∞, of which only ∞ belongs to the bank. Hence every projectivity identifying two such banks fixes both and is a scaling. The linear stabilizer is exactly H and every lift has norm order d, as above.

For two parameters with N(a)=N(a')=ζ, scaling equivalence requires a'H=aH or a'H=a^−1H. The common norm restricts this to a' in {a,−a,ζ/a,−ζ/a}. All four are distinct for the good parameters. The s−1 good parameters therefore give exactly (s−1)/4 classes. This also removes the finite small-field qualifications from the exact count; the earlier two-moment proof is a separate intrinsic-point certificate for generic parameters.
