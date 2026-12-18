# Even one additive height eigenmode is rigid at interior density

The [closed-family classification](https://github.com/eliottcassidy2000/math/blob/9001bd2e83fbc6db7929d285de2225019a7f23bd/research/tournament-fixed-gap-common-bias-exact-height-closure-classification.md) says that all bonds need a common right/left ratio for a whole family of single-prefix observables to close linearly. A weaker target is one strictly increasing eigenfunction of the form F=Σ_j f_j(H_j). An edge price depending only on the moving cut and its prefix height integrates exactly to such an additive potential. This note shows:

- If 3≤k≤m−3, an increasing additive eigenfunction exists **only at common bias**, so the general [configuration-dependent spectral pricing](./tournament-directed-port-context-prices-spectral-contraction.md) then genuinely needs more context under heterogeneous bias.
- With only two particles or two vacancies, heterogeneous bias is possible, but its ratios along the path must be strictly monotone unless all are equal. A four-site example attains the exception.

Here and below by an eigenfunction we allow subtracting a constant to center it.

## Isolate each coordinate without assuming the full family closes

Let d_j(h)=f_j(h)−f_j(h−1)>0. At an interior cut j and height L_j<h<U_j, the four configurations obtained by moving the single particle in (j−1,j) and the single particle in (j+1,j+2) independently have fixed H_j=h. They exist because the sites further left can hold h−1 particles and those further right k−h−1. Their mixed difference on F is zero. In L F only the contribution from L f_j sees both changed cuts; all other terms depend on at most one. Its mixed difference is, up to sign, ℓ_j d_j(h+1)−r_j d_j(h). Thus even one additive eigenfunction forces d_j to be geometric with ratio q_j=r_j/ℓ_j throughout its attainable height interval. Extend this finite sequence geometrically to other arguments; this also defines the extension at a boundary cut with only one attainable increment.

Compare now the two configurations of an upward hop crossing j from height h−1 to h. The central term of L F changes by −(r_j+ℓ_j)d_j(h). The left-neighbor term changes by ℓ_(j−1) d_(j−1)(h) if its exterior site is vacant, or by r_(j−1) d_(j−1)(h−1) if occupied; they agree using the geometric extension. The right-neighbor term analogously gives r_(j+1) d_(j+1)(h) (equivalently ℓ_(j+1)d_(j+1)(h+1)). Thus the eigenvalue equation for −λ requires, for every attainable upward increment,
```
(r_j+ℓ_j−λ) d_j(h) =
 ℓ_(j−1) d_(j−1)(h) + r_(j+1) d_(j+1)(h),
```
omitting a nonexistent neighbor. Conversely the square condition and these identities suffice, because the difference of L F+λF vanishes on every adjacent pair and the configuration graph is connected.

## A positive moment comparison

At any interior cut with two consecutive increments, divide the identity for the upper increment by that for the lower. It says q_j is a strictly positive weighted mean of q_(j−1), q_(j+1). At three increments this same mean must survive reweighting its two atoms by their respective ratios. The difference of the means is the positive weighted variance divided by the mean. Therefore three increments force both neighbors to equal q_j.

The number of increments at cut j is min(j,m−j,k,m−k). At density 3≤k≤m−3, every cut from 3 through m−3 has at least three, forcing equality from cut 2 through m−2. The two-increment means at cuts 2 and m−2 then force the endpoint ratios as well. Common bias suffices by the explicit closed-family theorem.

At k=2 or k=m−2 the interior cuts all have exactly two increments. Each interior ratio is thus either strictly between its neighbors or all three are equal. An equality propagates; otherwise there is no local extremum, so the full ratio list is strictly monotone.

## A real four-site exception

Take m=4,k=2 with right/left rates (2,1),(1,1),(1,2). The ratios are 2,1,1/2. Put d₁(1)=d₃(2)=1, d₂(1)=d₂(2)=3−λ, where
```
λ = (5−√13)/2.
```
The hop identities reduce to (3−λ)(2−λ)=3, with the endpoint rates exchanged producing exactly the required ratio 1 at the middle cut. All increments are positive. Therefore this gives an actual increasing additive eigenfunction, hence the true gap by the order coupling, even though the full one-observable-per-cut span cannot close. This distinguishes a single optimally chosen height price from a whole closed hierarchy. It is a local statement about the compressed hop graph, not about simultaneous placement in the other reserve clocks.
