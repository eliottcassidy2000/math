# The first late-prime threshold has a one-sided logarithmic correction

Fermat 323 · 2026-12-11

This resolves the m=1 case left by Fermat 322. Let ε=1/log y and
S_y=y∑_(p>y) B_p log(p/(p−1)), with independent B_p of means 1/p,
as in Euler's contact calculation for the original totient law.
Uniformly for u in any fixed compact real set,

    P(S_y>1+uε)
      = ε²[ζ(2)/2+u_−]
        + ε³[−4ζ(3)/3 + u_−²/2
              + u_+ (log ε + log u_+ −1)]
        + o(ε³),

where u_±=max(0,±u), with u_+ log u_+=0 at zero. In particular the
upper-side logarithm is present in the actual prime tail, and absent
on the lower side. At exactly one the cubic coefficient is
−4ζ(3)/3, not the −ζ(3)/3 of a homogeneous scale-invariant model.
These are scoped late-tail probabilities, not a derivative theorem
for the full law.

## 1. An ideal scale-invariant law, with the small jumps already included

Let X have the Poisson sum on 0<z<1 with intensity ε dz/z,
the [generalized Dickman law](https://www.columbia.edu/cu/simontavare/STpapers-pdf/ABT99b.pdf).
For clarity the only identities needed here follow directly from
its Laplace transform φ(s) = exp(ε∫_0^1(e^(−sz)−1) dz/z).
Differentiation gives −φ'(s)=ε φ(s)(1−e^(−s))/s; hence the
distribution function F satisfies xF'(x)=ε(F(x)−F(x−1)), with
F=0 on negative arguments. In particular for 0<x≤1,
F(x)=A x^ε where A=e^(−γε)/Γ(1+ε): comparing the large-s
Laplace behavior e^(−γε)s^(−ε) with A Γ(1+ε)s^(−ε) fixes
the constant. Thus

    A = 1 − ζ(2)ε²/2 + ζ(3)ε³/3 + O(ε⁴).

For u≤0 the statement with −ζ(3)/3 follows immediately by expanding
A(1+uε)^ε. For u≥0 put a=uε. Integrate the delay equation:

    F(1+a)−F(1)
      = ε∫_0^a [F(1+v)−A v^ε] dv/(1+v)
      = ε² a(1−log a)+o(ε³).

For the last equality, F(1+v)−A=O(ε v) from the delay equation;
replace 1−v^ε by −ε log v with error bounded by
ε²(log v)²/2 and integrate. Replacing 1/(1+v) by 1
also costs o(ε³). These bounds are uniform down to a=0.
Thus the ideal tail has the displayed one-sided cusp, with
−ζ(3)/3 instead of −4ζ(3)/3.

## 2. The prime intensity loses exactly ζ(3)ε³

Use z=y/p. The [classical quantitative prime number theorem](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/)
and partial summation replace the intensity ∑1/p at those z by

    ν(dz) = ε dz / [z(1−ε log z)],   0<z<1.

To justify at cubic order, truncate all jumps below η=ε^10.
Their expected sum is O(εη) in the prime and continuum models,
so the error of a threshold sandwich of width ε^4 is O(ε^7).
Poissonizing the independent Bernoulli prime indicators costs
O(∑_{p>y}p^−2)=O(1/y) in total variation. On [η,1] the
uniform interval discrepancy of the two intensities is smaller
than every fixed power of ε. The total mean in this interval is
O(ε log(1/ε)); four or more contacts have probability o(ε³).
Apply the interval discrepancy in one coordinate at a time
to each truncated half-space sum, and absorb the O(1/y)
difference per contact between z and y log(p/(p−1)) in the same
threshold sandwich. It is therefore enough to handle the
truncated continuum sum and its ideal counterpart, at
1+uε+O(ε^4). The ideal expansion in §1 is unchanged by the
sandwich and by restoring its tiny jumps, since F' is bounded
by O(ε) in a fixed neighborhood of 1.

On [η,1], write the ideal independent sum as the ν-sum plus
an independent removed Poisson sum of intensity

    μ(dz) = ε²(−log z) dz / [z(1−ε log z)].

In the excess of the ideal tail over the ν-tail, two or more
removed contacts have probability O(ε^4 log^4(1/ε))=o(ε³).
One removed contact with two or more retained contacts has
the same bound. One removed contact alone reaches the moving
threshold only for u<0, and its intensity in the width-O(ε)
interval at one is O(ε^4). The only term of cubic order is
therefore one removed z and one retained w with z+w>1+uε
and w≤1+uε. The no-other-contact factor is 1+o(1).
The extra restriction on w when u<0 removes o(1) from
the normalized integral: it is an O(ε) strip at the upper
w boundary, with at most O(log²(1/η)) integrated removed
density in the z coordinate. The half-space threshold can
also be set to 1 in the limit, uniformly for bounded u.
Indeed if the removed z<ρ, its companion w is within
O(z+ε) of one, giving O(ρ log(1/ρ)+ε log²(1/η))
in the normalized integral. If the retained w<ρ, the
same estimate, or a smaller one, follows by interchanging
the roles. First ε→0 and then ρ→0. Denominator factors
1−ε log z tend to one uniformly on the truncated range.

The remaining integral is exact:

    ∫_(z+w>1) [−log z] dz dw/(z w)
      = ∫_0^1 (log z)(log(1−z)) dz/z
      = ζ(3),

by the positive series for −log(1−z). Subtract this cubic
term from the ideal expansion. Coupling before counting is
important: separate counts for two and three contacts can
each contain a cutoff-dependent logarithm, while the removed
process computes their meaningful difference directly.
