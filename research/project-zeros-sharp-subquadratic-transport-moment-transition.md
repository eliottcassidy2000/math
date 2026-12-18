# Project Zeros: the sharp transport envelope below and above exponent two

[Gauss's joint transport bound](./project-zeros-joint-transport-all-even-moments-envelope.md), building on the [pinned chart-rank reconstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ff7f84fa88e5b4d1174d03ff21dfd20acbe3756e/sources/heraclitus-project-zeros-sharp-joint-transport-second-moment.md), gives one centered optimizer simultaneously for every convex function of the squared jump. Absolute moments between orders 1 and 2 are different: their sharp optimizer switches between an endpoint/zero law and a two-point law in one half-interval. Generically the subquadratic and superquadratic envelopes **cannot** be attained by the same coupling.

Normalize a coupling of mass κ>0 in [-R,R]², R>0, to unit mass. Let W₁ and D² be the unnormalized first and second moments of d=|x−y|. Put

    Z=1−d/R,
    μ=|E Z|=|1−W₁/(κR)|,
    v=E Z²=1−2W₁/(κR)+D²/(κR²).

Thus 0≤μ²≤v≤1. For 1≤p≤2 the sharp absolute marginal-moment difference is

    sup |∫|x|^p−∫|y|^p| = κR^p (1−L_p(μ,v)),

where
* if μ≤v, then L_p=v;
* if v<μ<1, set a=(μ−v)/(1−μ) and w=(μ−a)/(1−a). Then L_p=(1−w)a^p+w;
* if μ=1, then L_p=1.

For p≥2 the previous bound is 1−v^(p/2) in the same units. The displayed low-p law is simultaneous for all p between 1 and 2, but in general is a different law from the high-p one.

## Reduction to one constrained moment

At fixed d and A=max(|x|,|y|), first take same signs. Then B=min(|x|,|y|)=A−d. For physical exponent p≥1, A^p−(A−d)^p is nondecreasing in A, by convexity of A^p. With opposite signs, B=d−A and A^p−(d−A)^p also increases with A. If d≤R the opposite-sign maximum at A=d agrees with the start of the same-sign branch. Thus the overall bound at fixed d is R^p−|R−d|^p. Integration leaves exactly the minimum of E|Z|^p with prescribed first and second moments. Any feasible Z-law realizes this reduction sharply: conditionally on Z, take equal weight on (x,y)=(RZ,R) and (−RZ,−R). This keeps both marginals centered, realizes d=R(1−Z), and keeps every radial change of the same sign.

## Exact subquadratic extremizer

If μ≤v, use support {−1,0,1}: the total endpoint mass is v, and its difference gives the signed mean. For 1≤p≤2 the lower bound E|Z|^p≥E Z²=v is then sharp.

If v<μ<1, reflect Z if necessary so its mean is positive. The stated two-point law on a and 1 has the required mean and second moment: use a=(μ−v)/(1−μ) in v=μ−a(1−μ). Here 0<a≤μ<1. To prove optimality for 1<p<2, let P be the quadratic interpolant to z^p with value and first derivative at a and value at 1:

    P(z)=a^p+p a^(p−1)(z−a)+c(z−a)²,
    c=[1−a^p−p a^(p−1)(1−a)]/(1−a)².

On 0≤z≤1, Hermite's error has the sign of f'''(ξ)(z−a)²(z−1), which is nonnegative because f'''<0 on (0,1); use continuity at z=0. On −1≤z≤0 the same lower bound P(z)≤|z|^p follows by comparison to P(−z): its linear coefficient p a^(p−1)−2ac is positive, since c≤f''(a)/2 by monotonicity of f''. All distributions with the prescribed first two moments have the same expectation of P. The proposed law is supported at both contacts, so its p-moment equals that expectation. The endpoint exponents p=1,2 follow by continuity, or directly from E|Z|≥μ and E|Z|²=v. If the variance is zero the two-point formula simply gives zero mass at 1, as it should.

For 1<p<2 the optimizers of the scalar problem are unique (after choosing the sign of the mean), by the strict inequalities away from the contact set. For p>2 strict Jensen instead requires |Z|=√v. If 0<v<1 and μ²<v, the subquadratic laws above have nonconstant |Z|, so no coupling can attain both sharp answers simultaneously. This makes exponent two a real threshold: the rank identity reads the quadratic moment, while the tails favor incompatible profiles on its two sides.

The argument uses only a paired finite-measure filtration, not new information about M07097. For unrelated marked-information bridges, compare the [Platonic residue trace criterion](./exponential-integral-platonic-pole-stabilizer-ranks.md), the [Gilbreath integer defect lost by all parity reports](./gilbreath-depth118-step30-step210-identical-parity-integer-first-budget.md), and the [equal-area hook interaction](./chord-arc-chan-pak-two-cell-exchange-consecutive-odd-pairs.md). The quadratic tangent here is a sharp moment certificate, not a global height bound or an absolute-shtuka construction.
