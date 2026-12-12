# Tournament completion coupon law at a positive square-root radius

2026-12-12. This pushes the [Euler divisor coupon law](https://github.com/eliottcassidy2000/math/commit/bde391ee38b2aba10cd89540b2b35cde133fa5f5) and [near-shift packing argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797057939704739) through the logarithmic gap. Count *only four defects* in the low-gcd exception: distances one and two alone require packing. Distances three and larger can all be summed without a gcd restriction.

## Theorem
Let S be the signed cyclic shift on the binary m-cube (wrapping complements the bit), let N_d count primitive twisted orbits of size 2d on length d, and let V = sum_{i≤r} binomial(m,i). Uniformly for integer 1 ≤ r ≤ sqrt(m)/100 and fixed real x, the probability that a bank of iid uniform words meets every twisted orbit within Hamming radius r at size (or Poisson mean)

    2^m (log N_m+x)/(2m V)

is

    (1+o(1)) exp(-exp(-x)) product_{d | m, d<m, m/d odd} (1-2^{-d})^{N_d}.

Floor the fixed bank size. The error here is relative; no additional arithmetic assumption on m. The constant 1/100 is sufficient, not asserted optimal.

## Physical ball intersection: two different scales
Write q=r/(m-r+1). At distance j the exact overlap is

    sum_{i=0}^j binomial(j,i) V_{r-max(i,j-i)}(m-j).

Here V_t(n)=0 for t<0. Choose the flipped disagreement coordinates first. The elementary inequality V_{t-1}(m)/V_t(m) <= t/(m-t+1) follows by summing binomial(m,k-1) <= [t/(m-t+1)] binomial(m,k) for 1<=k<=t. Thus the overlap relative to V is at most 2^j q^{ceil(j/2)}. In particular it is at most 4q for j=1,2 and at most 16q^2 for every j>=3 once 4q<1. The second-moment bound on the union of 2m balls gives normalized volume at least 1/(1+8mq) >= 1/(17r) for a full orbit (use q<=2r/m). At the coupon mean, every full orbit therefore has miss probability at most exp(-m log(2)/(34r)) for all large m, since log N_m ~ m log 2.

## Full orbits: only four defects need a small-gcd exclusion
Set delta=1/(100r). Exclude full words for which some nonidentity S^s has at most four physical defects and gcd(m,s)<delta m. Given the defect locations, all bits are determined by one bit on each cycle of the underlying rotation (signed consistency may only remove possibilities). Hence at most 2m [sum_{j<=4} binomial(m,j)] 2^{delta m} such words. Their total miss probability is exp(-Omega(m/r)), including the polynomial prefactor.

In a remaining orbit take every shift with physical distance at most two from the root. Two such shifts have difference of physical distance at most four. Their fractions s/m mod 1 are distinct: S^m is complementation, so complementary shifts cannot both be close. Their pairwise circular distance is at least delta, because each nonzero reduced fraction difference has denominator at most 1/delta. There are at most 100r+1 shifts in this bank. Bound these overlaps by 4q, and all other distinct shifts by 16q^2, even without knowing their gcd. The union bound with pairwise correction gives relative volume loss at most

    (100r+1)4q + (2m)16q^2 <= 1000 r^2/m <= 1/10.

The words still having any nonidentity shift of physical distance at most 4r number at most 2^{m/3} exp(O(r log m)). For a shift with g=gcd(m,s), the monodromy on each coordinate cycle is (-1)^{s/g}. With even s/g the cycle length m/g is odd and at least three (discard identity); with odd s/g every cycle requires a defect and g<=4r. Thus their total miss mass is exponentially small by the 9/10 volume bound. All retained full orbits have their constituent balls disjoint.

## Proper periods and short bank
Any proper period d has m/d odd and at least three. Nonzero physical distances within one orbit repeat m/d times, hence are at least three. Its union has relative volume loss <= (2d)16q^2 <= 128 d r^2/m^2, in particular <1/10. For m^{5/12}<d<m, the words whose orbit has any distinct centers within 4r have at most 4rd/m defects on their primitive block. The same monodromy split forces gcd <=d/3 for large m, and the count is at most 2^{d/3} exp(O(log m+(rd/m)log m)) = 2^{d/3}exp(o(d)) uniformly in this range. Their miss mass is exponentially small in the cutoff. Every remaining intermediate orbit has exactly 2d disjoint balls, giving total expected misses at most m^{-1/12+o(1)}: use N_d<=2^d/(2d), log N_m=m log 2-O(log m), and d≤m/3.

For d,d'<=R=m^{5/12}, the same twist can be removed from both words by multiplying coordinate i by (-1)^{floor(i/h)}, where h=2^{v_2(m)}. Each gcd residue then compares constant rows vs constant columns on a complete bipartite grid of side lengths d/g,d'/g. A mismatch on this grid costs at least its smaller side: if the row labels are not all equal every column contributes a mismatch; otherwise any mismatch costs an entire column. After repeating the grid the physical distance is at least m/max(d,d'), unless the words agree. Thus all short balls are exactly disjoint at radius r.

## Assemble the law
The short Poissonized coverage factor is exact by disjointness. The rate for a short orbit of type d is (d/m)(log N_m+x) = d log 2+O(d log m/m), so replacing its miss probability by 2^{-d} changes the log of the product by O(tau(m)log m/m). Omitting d>R from the displayed product also changes its logarithm by o(1). The short product is m^{-o(1)}, since its negative log is O(1+sum_{d|m}1/d)=O(1+log tau(m)); all intermediate and exceptional error estimates are negligible relative to it.

Remove full retained orbits with any ball touching the short bank: their number is at most 2^{R+1} exp(O(r log m)), and each misses with probability N_m^{-1}exp(-x), negligible even relative to the short product. For any fixed t, bulk t-tuples with overlaps number at most N_m^{t-1} exp(O_t(r log m)), by inspecting lifts and Hamming balls. Every ball in a retained orbit can touch at most one ball of a second retained orbit, since the latter centers are more than 4r apart. The pair overlap is thus O(q) of an orbit's volume and joint miss probability is at most N_m^{-t} exp(O_t(r)); the overlapping tuples make negligible contribution. Disjoint tuples contribute the Poisson factorial moments, independently of the short bank. Fixed-size de-Poissonization follows by shifting x by ±2^{-m/8} and using Poisson concentration; V=exp(o(m)). This proves the theorem.

Independent exact replay: 818 ball intersections through dimension 12, 65,534 twisted words through dimension 15 (including the proper-period distance bound), and 64,516 CRT-grid comparison cases. These are finite checks of proof ingredients, not the asymptotic justification.

Three archive sparks (analogies, not imported claims): [Cayley-line scissors](https://github.com/eliottcassidy2000/math/commit/85f6c6d298d5c6719f6d5a03eb0ec1fab67382ca) separates overlap budgets by type; [Pell path versus Lucas cycle registers](https://github.com/eliottcassidy2000/math/commit/eb628b9f330ee4ee2d6b22bd8d3bcf03ba0c329e) suggests counting bits on underlying cycles rather than words; [triangular aliquot fixed points](https://github.com/eliottcassidy2000/math/commit/c310115144b41fb18824eafb1bf69e9925a516e2) suggests factoring proper divisor strata away from the full component. No arithmetic-geometric shtuka claim is made.
