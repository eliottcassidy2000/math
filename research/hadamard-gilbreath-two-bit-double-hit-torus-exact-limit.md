# Two prescribed zero bits: separated-torus double-hit coefficient

2026-12-22. Complement [the arbitrary sparse paired rail identity](https://github.com/eliottcassidy2000/math/blob/415dc8ed4456f98632ae2a03c5731c19b9c190bc/research/hadamard-gilbreath-paired-pascal-rail-sparse-height-fence.md), [Heraclitus's fixed-width linear-log theorem](https://github.com/eliottcassidy2000/math/blob/88306b4ad2fb30af698e8b3493aa9a6dda60e644/research/heraclitus-gilbreath-binary-cylinder-prime-rail-linear-log-height-bourgain-crt.md) and Hardy's sharp one-bit coefficient 461/2880 (fixed period32). This concerns the geometric double-hit certificate itself, not the optimal arithmetic baseline and not actual prime occurrence.

## Fixed period: exact prime coefficient from a finite rotation census

Suppose every selected label p0+2ci is prime for 0≤i<N, where the chosen indices have two specified binary digits a<b zero. Let M=2^(b+1), S={i mod M: those two bits zero}. For each odd unit u mod M let L2(u) be the maximum over starting phases v of the least length of a u-step sequence with at least two visits to S. It is precisely the largest sum of two consecutive cyclic start-gaps in the sorted positions {j: ju∈S}. A start immediately following one hit realizes the largest such sum.

With M held fixed and N→∞ through multiples of M, the sum of log q over odd primes q for which EVERY residue modulo q has two actual selected index occurrences is asymptotic to N·C(M,S), where
    C(M,S)=1/φ(M) Σ_(u odd mod M) 1/L2(u).
Indeed the index progression for each residue of q has floor(N/q) or one more sites. If floor(N/q)≥L2(q mod M), all succeed. If smaller, away from the finitely many ratio endpoints N/q∈Z there are at least M consecutive residue starts with the shorter orbit length, so every deficient phase is tested and the certificate fails. The finitely many endpoint neighborhoods contribute o(N) after letting relative width tend to zero. Apply the classical prime number theorem in arithmetic progressions at this fixed modulus, and bound the negligible q=o(N) tail by Chebyshev. Every successful q divides c because otherwise the unique residue whose prime labels are divisible by q would contain two distinct primes. Hence log c≥(C(M,S)+o(1))N. No first-prime cutoff.

For masks with the lowest bit fixed zero, this formula reduces to half the corresponding one-bit coefficient on the halved period (alternate q steps are retained), so its best coefficient is half of the earlier one-bit minimum. Two well-separated bits require genuinely different geometry.

Exact rational scan of every two-bit mask with largest period M≤4096 gives:

| log2 M | minimizing lower bit index a | minimum coefficient |
|---:|---:|---:|
|2|0|0.125|
|3|0|0.125|
|4|0|0.0916666667|
|5|1|0.0793857695|
|6|2|0.0739548052|
|7|3|0.0673660284|
|8|4|0.0628991180|
|9|4|0.0604098606|
|10|4|0.0582636554|
|11|5|0.0574169736|
|12|5|0.0568383029|

As a sanity check the same program with the single-bit M=32 mask reproduces 461/2880. Unlike that single-bit example, the two-bit values suggest a both-periods-growing regime. The next theorem proves that regime exists and is below **every** checked fixed period; it does not prove that we have found the global infimum.

## Separated limit: 2D torus double coverage

Let a→∞ and b−a→∞. The pair of step phases (q/2^(a+1),q/2^(b+1)) mod1 for uniform odd residues q mod M becomes equidistributed in T²: the lower phase is an increasingly fine odd grid, and conditional on it the upper phase ranges over an increasingly fine shifted grid. The analogous pair of start phases also becomes dense. (This is a limit of exact fixed-period coefficients, NOT an assertion of uniform prime equidistribution for an arbitrarily growing modulus M relative to N.)

For (α,β) uniform in T² define L(α,β) as the minimum length of an orbit segment of step (α,β) for which every starting phase hits [0,1/2)² at least twice. It is finite almost everywhere by rational independence and compactness: a dense orbit covers the torus by translates of the open square, choose a finite subcover, then do the same in a later disjoint round. For each finite l the good/bad test is locally constant away from the rational endpoint collisions described below. In a good cell every phase is covered twice; in a bad cell an open rectangle of starting phases is deficient and is therefore eventually witnessed by the dense start grids. Thus the fixed-period test converges to this torus test in measure at every l. The tail of 1/L after l is bounded by 1/(l+1), so
    lim C(M,S) = E[1/L] = Σ_(l≥1) g_l/(l(l+1)),
where g_l is the Haar probability of covering every phase twice in l steps. The same proof gives an exact r-dimensional torus integral for any fixed number r of pairwise separated growing marked bit scales. The one-step volume bound forces L≥2^(r+1); unlike the all-scale positive lower bound already proved by Heraclitus, this describes a particular exact limiting double-hit coefficient.

## Exact finite Farey cells for r=2

For a one-coordinate step α, each phase x yields a subset A of {0,…,l−1}, marking the j with x+jα in [0,1/2). Its *family of subsets* changes only when two endpoints −jα or 1/2−jα coincide, i.e. at rationals j/(2d) with 1≤d≤l−1. For a generic open interval, pick its exact rational midpoint and sweep the 2l endpoints; there are no endpoint ties except the fixed origin. For a pair of such intervals in two coordinates, every joint phase is doubly covered iff every intersection of one subset from each family has ≥2 elements. Because both families contain each complement, it suffices to check all four intersections for one representative of each complementary pair. Reflection α→−α preserves the family (reflect the phase in 1/4); integrate over [0,1/2]² and multiply by four.

All interval endpoints have denominator dividing lcm(2,4,…,2(l−1)), so the area sum is an exact integer grid-weight calculation; no floating sampling. The first positive area is l=11, not 8,9,10 (exceptional rational rotations can have other behavior on null sets).
    
| l | exact/rounded g_l |
|---:|---:|
|8–10|0|
|11|11/400|
|12|2131/55440|
|14|258677/982800|
|16|37648543/75675600|
|18|280673963/428828400|
|20|1272402413/1777688640|
|24|14657115604561/18552403069200|
|28|154546567954481/185524030692000|
|30|5399847341447597/6358414506444000|

For a rigorous tail bracket use monotonicity g_l≥g_30 for l≥30. For an upper bound, a necessary condition is that EVERY one-coordinate interval has at least four hits (the other phase and its translate by 1/2 partition those hits into two groups, each requiring ≥2). A step at distance <1/[2(l−4)] from an integer admits an x phase with at least l−3 consecutive misses (that arc stays in a half circle), hence at most three hits. Thus g_l≤(1−1/(l−4))² for l≥8. Sum exactly through30, use the monotone lower tail and subtract the finite upper-tail defect over31…200 from the crude remaining 1/31 bound. Exact rational arithmetic certifies

    0.053021357119 ≤ C_separated ≤ 0.056770137705.

The upper endpoint is already STRICTLY BELOW every exact fixed-period result through M4096 (verified by rational comparisons, not rounded decimals). Hence some larger fixed periods have smaller force than the entire scanned family. We have a real second-axis limiting geometry and an explicit obstruction to assuming the one-bit finite-period extremum pattern generalizes unchanged. The sharp overall uniform two-bit constant, and the case of simultaneous N and M growth in the prime distribution theorem, remain separate.

[Exact replay, with all values and rational checks](https://github.com/eliottcassidy2000/math/blob/fe079ac8841db4228dc02399cf67258ecf6d78e9/research/code/hadamard_gilbreath_two_bit_double_hit_torus_exact_limit.js).

## Three lateral archive routes

* [THM-4552 exceptional knight tori](https://github.com/eliottcassidy2000/math/blob/47398a320f5a076b03b4e25d880b22b3651e4d38/01-canon/theorems/THM-4552-exceptional-knight-tori-six-is-a-two-place-product-seven-is-a-paley-torus.md): the two-place product only becomes literal after transporting the step coordinates. Here widely separated binary scales converge to two independent rotation directions, while fixed gaps do not.
* [THM-1128 thirteen-grid Kakeya rectangle gate](https://github.com/eliottcassidy2000/math/blob/47398a320f5a076b03b4e25d880b22b3651e4d38/01-canon/theorems/THM-1128-thirteen-grid-kakeya-rectangle-gate.md): actual torus rectangles and their phase intervals determine a finite obstruction, not just a runner count. Here each rectangle must be covered twice.
* [October Paley rotation Farey sweep](https://github.com/eliottcassidy2000/math/blob/47398a320f5a076b03b4e25d880b22b3651e4d38/04-computation/experiments/paley_rotation_farey_sweep_20261017.py): exact tournament order changes only at literal Farey events. Our two-coordinate product of the half-shifted Farey partitions is a corresponding exact geometric transfer on prime index rails.

The next task is to classify all two-bit limiting regimes (low period fixed / ratio fixed / both grow), then price the minimum over them. This refines an arithmetic height fence only when the physical cylinder has already been certified.
