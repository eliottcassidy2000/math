# Exact mixed split-prime profile threshold at Q=27a²

This answers the mixed-profile question in the [five-transfer note](https://github.com/eliottcassidy2000/math/blob/36eb9135dc280c771a38a68e5adc1a9874b03bef/research/riemann-pollock-hexagonal-boundary-five-transfers.md) and sharpens the sufficient five-total-factor condition from [Gauss](https://github.com/eliottcassidy2000/math/blob/3645ab057c330bf63723ae079577df631262ad5a/research/gauss-pollock-sharp-five-split-factors.md).

For even a>0, let e_i be the positive valuations of a at distinct split primes p_i≡1 mod 3. A profile guarantees positivity in the chart for **every choice of its named primes** exactly when ∏(e_i+1)≥6. Thus (2,1) and (1,1,1) already suffice: a fifth split factor is not needed. This is not a statement that every particular profile below the threshold fails.

For sufficiency choose any six angle sums indexed by 0≤j_i≤e_i, modulo the 60° units. They are distinct modulo units by prime valuations of the ratios π_i/π̄_i. Their closest adjacent pair has a gap at most 10°. Their difference lies in the allowed allocation box [−e_i,e_i] and is nonzero modulo 60°. Applied to vertical (0,3a) it gives 0<|x|≤√27·sin(10°)a<a, then |y|<3a. In fact the four terms are distinct and nonzero: with absolute x>0 and y>0, y≥3a cos(10°), 3a−y<a−|x| follows more sharply from y≥3a cos(10°), |x|≤3√3a sin(10°) and 3cos(10°)−3√3 sin(10°)>2. Index 1 cannot come from 3a−y since y=3a−1 would give x²=18a−3≡6 mod 9. Index 1 cannot come from a−|x| since |x|≤√27 sin(10°)a<0.91a and any such profile has a≥2·7² (indeed larger).

For necessity, box size below six means no split prime, one prime of exponent 1–4, or two of exponents (1,1). A pure ramified shell has only the vertical orbit; the 73 witness in the linked note fails for exponent four and for all smaller exponents by inclusion of the allocation boxes. For (1,1) choose a=2·13·19, and set u=√−3. The ratios (23+7u)/26 and (11+21u)/38 generate all allocations from the vertical seed (and the six units). For the four nontrivial cases modulo reflection, the exact minimum of |x|/a is:

- 13 only: 126/52.
- 19 only: 90/76.
- Product: 3348/1976.
- Quotient: 2592/1976.

All exceed 1; the vertical orbit also fails the rectangle. At this same profile the named primes 7 and 13 give a positive packet, as in [the 49/91 repair](https://github.com/eliottcassidy2000/math/blob/ad5e57ee3333d303d5bb5567c6992a6733f2dfc1/research/pollock-split-prime-hexagonal-positivity-49-91.md). This is a uniform one-shell cutoff, not coverage for general Pollock targets.
