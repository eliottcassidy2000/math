# The Nim rank ladder has an exact minimum tap cost at dyadic widths

The [reversible Nim information-loss ladder](https://github.com/eliottcassidy2000/math/commit/4358240416f1d7e69e704211b0c8157f5c6eebf3) can choose a rank-k cyclic convolution. For width n=2^m, a single binary cyclic tap of rank 1≤k≤n requires exactly
  2^popcount(n−k)
nonzero impulse-response sites, in the best case. The same construction attains the minimum and minimizes the span of the tap within a contiguous cyclic arc. With arbitrary nonnegative per-site costs there is an exact linear-time minimum-cost decoder: fold the costs by sums on the high valuation bits and minima on the low bits. These are costs of the effective single cyclic tap; no optimality across *all* reversible multilane rules is asserted.

Work in F₂[x]/(x^n−1)=F₂[x]/((x+1)^n). Multiplication by the tap P has rank n−v, where v is the exact exponent of x+1 in its degree-<n representative, provided P≠0 (rank zero is the zero tap). Write n=2h and P=A+x^h B with deg A,deg B<h. Then
  P=(A+B)+(x+1)^h B.
If v≥h then A=B and v−h is the exact valuation of B. Every occupied site of B therefore uses both opposite sites of P. If v<h then A+B has exact valuation v. For each occupied site of A+B exactly one of the two paired sites of P is occupied; for an unoccupied site any double insertion can be discarded without changing this valuation. For site costs c_i the full minimum recursion is consequently:
  v≥h: replace every opposite pair's costs by c_i+c_(i+h), use valuation v−h;
  v<h: replace them by min(c_i,c_(i+h)), use valuation v.
The length-one base with valuation zero requires its sole site. Each reduction halves the width, so both minimum cost and an attaining tap are found in linear time. For unit costs each one bit of v doubles the required support and each zero bit keeps it. The tap (1+x)^v attains the answer by the binary factorization and has degree v. An occupied arc of fewer than v+1 consecutive sites cannot achieve valuation v: rotate the arc to start at zero (multiplication by x is a unit) and compare its degree with v. Thus the same tap minimizes contiguous arc length.

For completeness the full weight enumerator follows too. Let W_(m,v)(z) count all taps of this exact valuation by their support size. For h=2^(m−1),
  W_(m,v)(z)=W_(m−1,v−h)(z²) if v≥h,
  W_(m,v)(z)=(1+z²)^h W_(m−1,v)(2z/(1+z²)) if v<h,
with W_(0,0)=z. In the second formula a low digit one can be placed on either member of its pair (factor 2z), and a low zero permits neither or both (factor 1+z²). Reading leading terms gives a closed count of minimum taps: for each bit position j from 0 to m−1 where v has a zero, multiply by 2 raised to 2^popcount(v mod 2^j); the one bits add no choices. These formulas count literal rotations separately and apply to the uniform-fibre Nim construction only via the rank of its effective cyclic tap.
