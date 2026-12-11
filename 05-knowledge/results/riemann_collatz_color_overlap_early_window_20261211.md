# Closest frequency colors control the early-window carry-clock overlap

**PROVED** (large-signal asymptotic of the fixed-quotient Gaussian
experiment). This complements the late-window optimization in the
[weighted rotation law](kaczynski_collatz_weighted_quotient_mixing_and_tuning_20261211.md).
The clock limit is taken first at each fixed energy, and then the
limiting energy tends to infinity with a fixed allocation. No finite
Collatz descent claim or all-window TV optimizer is asserted.

Fix quotient index d≥4. Normalize the energy allocation to weights
v_a summing to 1 on unit frequency colors modulo d, combining conjugate
colors if desired. Let X_0,...,X_(d−1) be the normalized Gaussian
projections of the d rotated means. They have unit variance and
correlations

    ρ_ij = Σ_a v_a cos(2π (i−j) a/d).

Set r=sqrt(2λ) and write the component likelihoods as

    q_i = exp(r X_i − r²/2)/d,      L = Σ_i q_i.

Define ρ_* = max_(i≠j) ρ_ij, M_* the number of unordered maximizing
pairs, and α=1/[2(1+ρ_*)]. Every distinct pair has ρ_ij<1 because
all active a are units. The average off-diagonal correlation is
−1/(d−1), so ρ_*>−1/2 and α<1. Let Φ be the standard normal CDF and
write the allocation-independent benchmark

    B_d(r) = d[1−Φ(r/2+log(d)/r)] + Φ(−r/2+log(d)/r).

Then the overlap with uniform has the expansion

    1−TV = B_d(r) − (1+o(1)) ·
       [M_* d^(−2α) Beta(1−α,1−α)/(2π α² sqrt(1−ρ_*²) r²)]
         exp[−r²/(4(1+ρ_*))].

Thus the first allocation-dependent term is determined by the
**closest pair of rotated means**, with its multiplicity. Its exponent
alone had no analogue in the late-energy first variation.

## Consequences for allocation

If the unit colors are not all in a single sign orbit, concentrating
on any one sign orbit gives strictly greater TV at high enough energy
than that fixed spread allocation. Indeed ρ_*≤cos(2π/d), with
equality exactly for single-sign-orbit allocations: an offset achieves
the bound only if it sends every active color to ±1. Larger ρ_*
gives an exponentially larger positive correction to TV at this
order. The comparison is pointwise in the fixed alternative, not
uniform over allocations converging to a vertex with energy.

The equal allocation minimizes ρ_*: it is the average under
multiplication by the available frequency group, and ρ_* is a convex
maximum invariant under that group. Thus balance minimizes the
allocation-dependent correction on its exponential scale; if there
are ties, the multiplicity and higher corrections can matter. For
prime d with the full unit group, balance is the unique minimizer
over sign-orbit allocations: its off-diagonal correlations are all
−1/(d−1), and equality in the average lower bound forces them all
equal. Finite Fourier inversion of the symmetrized color weights
then forces balance. In that case every fixed nonbalanced alternative
has larger TV at high enough energy.

## Proof: a two-signal boundary integral

The overlap is E min(1,L). The sum of the individual overlaps is
Σ E min(1,q_i)=B_d(r), by an elementary Gaussian tilt. Let

    h(x,y)=min(1,x)+min(1,y)−min(1,x+y).

This is nonnegative. The pair's expected h is the loss from double
counting its overlap. For a pair of correlation ρ in (−1/2,1), put
a=1/[2(1+ρ)], and transform the bivariate normal density to
u=log q_i, v=log q_j. The density is exactly

    exp[−r²/(4(1+ρ))] d^(−2a) / [2π r² sqrt(1−ρ²)]
        · e^(−a(u+v))
        · exp[−((u+log d)²−2ρ(u+log d)(v+log d)+(v+log d)²)
                 / (2r²(1−ρ²))].

The final factor is at most 1 and tends pointwise to 1. The remaining
integral against h(e^u,e^v) is finite and elementary:

    ∫∫ h(x,y) x^(−a−1)y^(−a−1) dx dy
                   = Beta(1−a,1−a)/a².

Indeed h(x,y) is the measure, in ds, of s∈[0,1] with s≤x and
1−s≤y. Integrating first over x≥s and y≥1−s gives the beta integral.
Dominated convergence proves the exact prefactor for the pair.

For every nonmaximal pair, choose an intermediate correlation
ρ' between max(ρ,−1/2) and ρ_*. Since h(x,y)≤min(1,x,y) and vanishes
when max(x,y)<1/2, its expectation is bounded by two oriented terms
of the form E[1_(q_i≥1/d) min(1,q_j)]. Such terms increase with
correlation by layer cake and monotonicity of bivariate Gaussian
upper quadrants (differentiate the density in ρ, which equals its
mixed spatial derivative, and integrate). This remains true at
degenerate correlation by continuity. At ρ' the density formula
bounds the oriented term by O(r^-2 exp[−r²/(4(1+ρ'))]): the weight
1_(u≥−log d) min(1,e^v) is integrable against e^(−a(u+v)).
Thus every nonmaximal pair is exponentially negligible.

Finally add the maximal pairs without double-counting triple overlap.
For a fixed realization, if all q_i<1/d the defect and all pair terms
vanish. Otherwise order q_i≥q_j≥q_k≥... . Subtracting h(q_i,q_j)
from the total defect changes it by O_d(min(1,q_k)), since each
additional component contributes at most its own overlap. The sum
of pair terms other than h(q_i,q_j) is also O_d(min(1,q_k)).
Hence the error is bounded by a fixed sum over distinct triples of
1_(q_i≥1/d) min(1,q_j,q_k). If (i,j) is nonmaximal, the previous
oriented bound suffices. For a maximal pair, condition on fixed
u=log q_i and v=log q_j. The conditional mean of X_k/r tends to

    (ρ_ki+ρ_kj)/(2(1+ρ_*)) ≤ ρ_* /(1+ρ_*) < 1/2,

and the conditional variance of X_k/r tends to zero. Thus q_k tends
to zero in conditional probability. The same oriented integrable
majorant and dominated convergence give an o(1) relative error at
the maximal-pair scale. This proves the expansion even when the
Gaussian vector has dependent or linearly constrained coordinates.

**Dictionary entry:** a global gauge mixes whole Gaussian positions.
At low signal the signed-frequency energy distribution controls a
quadratic fluctuation; at high signal the contact graph of the rotated
means controls the first correction. The nearest-neighbor count is
a geometric readout of the quotient, not the number of physical
binary words in any individual carry fiber.
