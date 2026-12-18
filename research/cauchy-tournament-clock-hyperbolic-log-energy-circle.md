# In a strict gap, marked jets read a logarithmic energy circle

The [band-edge energy-circle reconstruction](https://github.com/eliottcassidy2000/math/blob/07a1fe2d3855f98964bc68638abd768f9602c4a5/research/tournament-clock-second-jet-recovers-marked-energy-circle.md) extends to multipliers c with |c|≠1, but physical energy is no longer additive on the marked circle. Its logarithm supplies the correct coordinate.

Let x_(j+p)=c x_j be a locked wave at λ₀, with positive periodic masses, and set a=c². At each marked zero i put

    E_i = Σ_(i<t<i+p) m_t x_t²,
    H_i = x_(i+1).

For a pair of marks i<j<i+p denote the energy between them by e. Then E_j=E_i+(a−1)e, since energy shifted by a period scales by a. Also E_(i+p)=aE_i. Thus θ_i=log(E_i)/log(a) modulo 1 gives a circle coordinate, strictly increasing as the marks are traversed. All gap energies are positive, since consecutive zeros are impossible.

Write J(S) for the first nonzero coefficient of the mixed mass response on S in powers of λ−λ₀ (unit mass switches, one per named mark). The [open-gap product rule](https://github.com/eliottcassidy2000/math/blob/92555c053a7d3be0991c9d31f36474a33e7d699a/research/tournament-clock-hidden-mass-mixed-jet-order.md) and its sign give the exact normalized pair read

    J({i,j})/[c J({i})J({j})]
      = e(E_i−e)/(E_i E_j)
      = (r−1)(a−r)/[(a−1)²r],  r=E_j/E_i.

Here the open interval Dirichlet derivative is its energy divided by H_i H_j: differentiate the recurrence for the solution with values 0,1 at i,i+1, sum the discrete Wronskian over the interval, and use x_(j−1)=−H_j. In a wrapped gap the last H is c times the first. Thus for k marks the product of the k gap derivatives divided by the k singleton gap derivatives contributes c^(k−1) times the product of gap energy fractions; the factors (−λ₀)^k cancel. This also verifies the same formula at either sign of c.

With δ=θ_j−θ_i mod 1 and L=|log a|, the absolute raw pair ratio |J({i,j})/[J({i})J({j})]| is

    [cosh(L/2)−cosh(L(δ−1/2))] / [2 sinh²(L/2)].

It is strictly increasing in the shorter circular distance δ∈[0,1/2]. Its band-edge limit is δ(1−δ). The multiplier is recovered up to reciprocal from the baseline trace, which determines L. The absolute pair ratio above is independent of that reciprocal choice. Consequently an anchor and a nonantipodal pivot recover the logarithmic energy circle up to rotation and reflection with at most 2n−3 pair readings on n≥2 named marks: the anchor fixes each unsigned offset, and the pivot separates the two signs unless they were already the same point. If all other marks are antipodal to the anchor there are only two marks.

Furthermore, for an oriented list of successive arcs with lengths δ_i in this logarithmic coordinate,

    J(S)/∏_(i∈S) J({i}) = c^(k−1) ∏_(i∈S) [(a^δ_i−1)/(a−1)].

Reflection does not change that product. Replacing c by 1/c also leaves the normalized k-fold read unchanged, since each factor is multiplied by a^(1−δ_i) and the arc lengths sum to one. Thus the same reconstruction gives all higher leading mixed interactions, not just the geometry. It does not reconstruct individual masses or higher Taylor coefficients beyond the leading mixed interactions. This is a path-model statement, distinct from arithmetic descent.
