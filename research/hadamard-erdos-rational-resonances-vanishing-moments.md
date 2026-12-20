# The six omission resonances cancel through quadratic order

In the shared omission host, write C(d) for the spread-three limiting frequency minus 1/2 at fixed detuning d=qb-pc. The [explicit six-value law](https://github.com/eliottcassidy2000/math/blob/014d8ec982dc8c94af1dd5a0542275757fc10aac/research/hadamard-erdos-spread-rational-detuning-six-resonances.md) and [Neményi's independent evaluation](https://github.com/eliottcassidy2000/math/blob/a858dadc11466a4ee1675a58af5f9344b99b7cf1/research/nemenyi-erdos-explicit-six-rational-detuning-densities.md) reveal a cancellation not visible in any one resonance:

    sum_d C(d) = sum_d d C(d) = sum_d d^2 C(d) = 0,
    sum_d d^3 C(d) = (q-p)/6,
    sum_d d^4 C(d) = -pq.

Here overlapping resonances add, including p=q=1. Consequently any symmetric detuning window containing all six resonances has mean limiting density exactly 1/2; more generally every quadratic weighting of the detunings annihilates the defect. The first signed diagnostic is cubic, and only if the shores have unequal slopes. A symmetric diagnostic first sees the quartic.

To verify, multiply the measure by 12pq and write it as

    -2 delta_0 + 2 delta_(-p) + 2 delta_q - delta_(q-p)
                  - p/(p+q) delta_(-(p+q)) - q/(p+q) delta_(p+q).

For degree j>=1 its moment is 2((-p)^j+q^j) - (q-p)^j - ((-1)^j p+q)(p+q)^(j-1). Evaluating degrees 1 through 4 gives the formulas, and total mass is zero by inspection.

Equivalently, for a smooth test f and a large detuning scale H, the sum of deviations weighted by f(d/H) is

    (q-p) f'''(0)/(36 H^3) - pq f''''(0)/(24 H^4) + O_(p,q,f)(H^-5).

This is a statement about averaging the limiting resonance defects. If applying to finite shores one must separately account for the finite-height errors, which need not be smaller than the moment term.
