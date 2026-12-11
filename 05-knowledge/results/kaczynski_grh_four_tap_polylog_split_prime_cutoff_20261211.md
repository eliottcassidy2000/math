# Four prime cutoffs and a polylogarithmic conductor range for the split sign test

The [single split-prime cubic sign](grh_single_split_prime_sign_cubic_knots_20261210.md) detects all Dirichlet conductors dividing q. Its sliding average can be replaced by **one amplified dilation**. This reduces the number of distinct prime cutoffs to four and the maximum cutoff to O(log(q+3)^4 X), instead of X exp(O(√log q)). A real sensitivity normalization at s=3/4 is kept fixed, so the gain is not obtained just by shrinking the entire comparator and keeping its margin. The sign is still not proved independently of GRH.

Let C_q(X)=Σ_(ℓ prime, ℓ≡1 mod q) log ℓ (1−ℓ/X)_+, and D_a f(X)=f(aX). Put

    P=(D_4−2)^2(4−D_4),
    d=ceil(C log(q+3)),   A=d^4,
    T_q(X)=d^(-3) D_A P C_q(X),

where C is a sufficiently large absolute constant. Then all primitive Dirichlet L-functions of conductor dividing q, including ζ, satisfy RH if and only if

    T_q(m³) + (1/2)m^(3/2) ≥ 0

at every sufficiently large integer m. The eventual starting point may depend on q. The four taps are AX,4AX,16AX,64AX. Rational log approximations and the integer floor of the square root work as in the existing cubic criterion.

## Why the dilation pays for conductor and retains a real detector

The multiplier is H_q(s)=A^(s−3/4)(4^s−2)^2(4−4^s). It keeps the same positive value at s=3/4 for every q, has the same zeros at 1 and 1/2 as P, has no zero in the open strip 1/2<Re s<1, and is positive for real s there. Thus the principal term, central roots and square bias are removed by the inherited mechanisms.

On the critical line the extra absolute factor is A^(-1/4)=1/d at **every** ordinate, without a Nyquist range or an alias tail. The remaining P factor is absolutely bounded on this line. The [uniform Dirichlet zero count](https://arxiv.org/abs/2005.02989) gives Σ_ρ(1+|Im ρ|²)^(-1)≪log(q+3) for every primitive constituent. Hence under GRH the total absolute Riesz residue coefficient is O(log(q+3)/d) after averaging the characters, which is less than 1/8 for the chosen C. All the other parts of the forward proof for the inherited sign test are unchanged: for fixed q, after removing the principal pole and annihilating the leading square term, they are o_q(√X). The reverse argument is unchanged too: the sign at cubic knots extends with o_q(√X) interpolation error, positivity forces a real singularity at the abscissa, and any real off-line pole still has strictly negative residue. The scale dilation is entire and nonzero, so it cannot erase an off-line mode.

There is a sharp positive-gate interpretation of the range cost. If B(s)=∫_(1≤a≤A) a^(s−1/2) dμ(a) for a nonnegative finite measure, normalize B(3/4)=1. Then B(1/2)≥A^(-1/4), since a^(1/4)≤A^(1/4). The full critical-line modulus has its supremum at ordinate zero, and equality in this bound is attained by the pure endpoint mass. Thus among positive dilation gates, a uniform line-multiplier suppression to size O(1/log q), with the indicated real sensitivity held fixed, costs at least order log(q)^4 in cutoff ratio. This is a statement about the particular absolute-suppression method, not a lower bound for all prime sign filters.

More generally one can pin the sensitivity at any fixed rational σ_*∈(1/2,1), obtaining largest cutoff O_(σ_*)(log(q+3)^(1/(σ_*−1/2)) X) using a perfect-power dilation so all coefficients remain rational. The tradeoff is explicit: narrowing the cutoff asks the normalization to privilege a real off-line exponent farther to the right. The unresolved work is an arithmetic inequality for the actual signed prime row, not another proof from the zero sum.
