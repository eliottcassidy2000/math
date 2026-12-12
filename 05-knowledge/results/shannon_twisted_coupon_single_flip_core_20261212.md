# Single-flip cores lift the full divisor coupon law to m/sqrt(log m)

2026-12-12. This advances the [m/log m proof](https://github.com/eliottcassidy2000/math/commit/910c1f9ff2aa201eb04107d98a75c3e93e571e09), using the [distance-two shift observation from the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1797057968008359).

**Theorem.** The unchanged multiplicative full divisor coupon law in the preceding proof holds uniformly through integer radius r <= 10^(-5) m/sqrt(log m), with the same center, at all clock lengths, for fixed-size or Poisson iid banks. The constant is sufficient, not sharp.

## Exact structural lemma for the first distance band
Let S be the signed shift of a primitive full length-m word w, and K the number of shifts at distance at most two, including identity. If K>20, w is a one-flip perturbation of a unique word z. The close shifts are exactly the stabilizer of z, whose orbit has 2g elements with g=m/K and K odd. At most g 2^g full word orbits arise with that g.

Proof. At most 2 sum_(l=1)^4 phi(l)=12 shifted positions have underlying permutation order <=4. Thus choose a close shift s with order L=m/gcd(m,s)>=5. Its coordinate cycles have constant signed monodromy (-1)^(s/gcd(m,s)).

If monodromy is negative, there is at least one defect on each cycle and the number is odd there. At distance at most two there are either one or two cycles, each with exactly one defect. For one cycle S^s generates the signed shift group; its u-th power has distance min(u,2m-u), as the defect moves across distinct coordinates up to complementation. Thus K<=5. For two cycles S^s generates the even subgroup (s/2 is odd and coprime to m/2); within it the same formula gives 2 min(u,m-u). Only three even shifts can be within distance two. If any odd shift is close, all close odd shifts differ from it by one of the at most five even shifts of distance <=4. So K<=8.

If monodromy is positive, L is odd and there must be exactly two defects, in one coordinate cycle. After gauging signs along that cycle, it consists of one interval of each bit; all other cycles are constant. If the minority interval has length at least two, a close shift cannot move the exceptional cycle: a constant versus a nonconstant cycle would cost at least two disagreements at each of two cycle positions. A shift preserving the exceptional cycle acts there as a rotation or a complemented rotation (it commutes with the L-cycle after gauge). Its action is faithful: the shifts preserving the residue are precisely S^(su) and S^(su+m), u modulo L. A nontrivial ordinary rotation costs at least four unless it is one of the two unit rotations. For a complemented rotation to cost <=2, the minority interval must have length (L-1)/2, and only the two starting positions that move that interval disjointly from itself work. Thus K<=5.

The remaining case is minority length one. Erase it to obtain S^s-fixed z at distance one. For any close shift t, z and S^t z are both S^s-fixed and at distance <=4; nonzero disagreements between these two words would occur in blocks of L>=5, impossible. Conversely every shift fixing z moves the one flip to at most one new coordinate and is close. Thus the stabilizer has size K. Any alternative repaired word satisfying the same close-shift stabilizer would have distance <=2 from z, impossible since invariant differences repeat K times. Finally the type-g core has at most 2^g primitive words and its stabilizer has g orbits on flip locations, so the indicated orbit-count upper bound follows.

## Coupon estimate

Use the distance-band proof of the m/log m note with q=r/(m-r+1), a=8q and M=max_j K_j a^j. When M<=1/4 its broad rare bank, short-bank coupling, intermediate estimates, and bulk Poisson argument are unchanged. If M>1/4 and a maximizing band has j>=2, the same split pays the entropy with surplus exponent at least (log 2)/(24 a^j); now a^-2 is already a sufficiently large constant times log m. It pays m^(4j+3) and the sum over d,j,K exactly as before.

If j=1 maximizes, a proper period does not occur: proper distinct lifts are at least three apart, so their K_1 is one. For a full orbit, aK_1>1/4 implies K_1>20 eventually. The structural lemma writes the orbit as one flip over a core of type g=m/K_1. Its miss probability is at most exp(-g log(2)/(12a)), by the same union bound. The total miss mass is therefore at most

    sum_(g>=1) g 2^g exp(-g log(2)/(12a)) = exp(-Omega(1/a)).

This uses core-orbit counts, not labeled defect positions. The mass is exp(-Omega(sqrt(log m))), negligible even relative to the short product, whose negative log is O(log log m) by the reciprocal-divisor bound. Thus the full relative law persists with no change of factor.

Replay: 90,762 primitive words (exhaustive through 15 starting at 9, then seeded by one-flip perturbations of shorter repeated cores through m=28); 786 had K>8 and each had exactly one matching repair, with K as large as 27.

New archive sparks: [two different carry mechanisms](https://github.com/eliottcassidy2000/math/commit/5319ac5ed3710bfb441067ef97d1f295195e56ee) suggested splitting monodromy parity before comparing masks; [the order-five near-transitive one-arc class](https://github.com/eliottcassidy2000/math/commit/7342781c27c2cfac8f63354173073baa9ee032d1) suggested constructing a literal one-flip repair; [the golden-shadow constant-period family](https://github.com/eliottcassidy2000/math/commit/c1e2ba433718c69f44d8b9aa54aa3839f26d1bb6) suggested counting repaired period types instead of marked defects. These are inspirations, not imported claims.
