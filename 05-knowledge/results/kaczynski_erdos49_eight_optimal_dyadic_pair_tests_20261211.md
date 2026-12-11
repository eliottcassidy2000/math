# Erdős #49: eight prime pairs are optimal in the dyadic conflict family

2026-12-11. In Hadamard's [31-pair reduction](hadamard_erdos49_dyadic_31_pair_test_20261211.md), eight fixed pairs suffice, and seven cannot supply the required raw deletion coefficient even if all selected edges are disjoint. The overlap hypothesis can be dropped: a classical upper sieve supplies it unconditionally. The eight *pair asymptotics* in short windows remain open.

Use the pairs (k,b):

    (2,1), (3,1), (3,3), (4,1), (4,3), (4,5), (4,7), (5,15).

Their edge is between 2p and 2^k q with p=2^(k−1)q−b, odd b in (0,2^(k−1)). Their exact singular-series weights per unit H/log²X are, in units C₂,

    1/2, 1/4, 1/2, 1/8, 1/4, 1/6, 3/20, 1/6.

Indeed the coefficient for (k,b) is 2C₂/2^k times the factor ∏_(l|b)(l−1)/(l−2) over odd primes. Here the two endpoints fit in the window iff q lies in a window of length H/2^k+O(1), as in Hadamard's proof. The total is (253/120)C₂>log 4, so with the same uniform short-window Hardy–Littlewood asymptotic restricted to these eight pairs, their isolated-edge matching pays the entire second-order dyadic excess.

## The overlaps are negligible without a third-prime conjecture

The large endpoints have 2-adic valuation k≥2 and the small endpoints valuation 1, so every collision is within one side. At a shared high endpoint, k and q are fixed and two different b yield three nonproportional linear forms q,p₁,p₂ in q. At a shared low endpoint p, solve q_i=(p+b_i)/2^(k_i−1) on the one compatible residue class of p modulo the fixed lcm. If b₁≠b₂, these and p are three pairwise nonproportional affine forms in one integer progression variable. If b₁=b₂ and k differs, one q is a nontrivial power of two times the other, impossible for large primes. All possible triple counts are therefore O(H/log³X) by the [fixed-form Selberg upper sieve](https://jtnb.centre-mersenne.org/item/JTNB_2006__18_1_147_0/). To use it on any translated window, the congruence counts in the sieve are H ν(d)/d+O(ν(d)) independently of the starting point. Choose the sieve level a small fixed power of H, and use H=X exp(−O(√log X)) to replace log H by log X; all target prime values are far above the sieve level. If a triple has a fixed local obstruction, all large instances vanish instead. The graph degrees and number of triple types are bounded since the bank is fixed. Dropping every colliding edge costs O(H/log³X). Thus the eight pair asymptotics alone suffice for the previous conditional Hall conclusion.

## Optimal count within this family

The eight displayed weights are the eight largest possible, including ties. For k=6,7, an odd b<2^(k−1) has at most two distinct prime factors (3·5·7=105); its product of multipliers is at most 8/3. Thus its normalized coefficient is <1/8. For k≥8, the multiplier is ≤(2/√3)√b: isolate the factor at 3 and use (l−1)/(l−2)≤√l at every l≥5. Hence the coefficient is ≤(2/√3)2^(−(k−1)/2)<1/8. The finite audit k≤5 is immediate by factoring the odd b≤15: the sole extra maximum at k=5 is b=15. The sum of the best seven is (119/60)C₂<log4. This is optimal for the coefficient in this particular edge family, not a statement that no other conflict construction could use seven tests.

For a rational certification without requiring a published decimal value of the twin-prime constant, C₂≤(3/4)(15/16)(35/36)<0.684. Conversely over omitted primes p>100 the sum of reciprocal squares (p−1)^(−2) is at most Σ_(j≥51)1/(4j²)≤1/200, so C₂≥(199/200)∏_(3≤p≤100)(1−1/(p−1)²)>329/500. The last inequality is the finite integer comparison below. The geometric expansion of log4=4Σ_(j≥0)3^(−2j−1)/(2j+1) gives 1.38<log4<1.387. These rational bounds imply both strict comparisons.

    let A=199n,B=200n;
    for(let p=3;p<=100;p+=2){
      let ok=true; for(let d=2;d*d<=p;d++)if(p%d===0)ok=false;
      if(ok){const u=BigInt((p-1)**2); A*=u-1n; B*=u;}
    }
    if(500n*A<=329n*B) throw Error("lower certificate");

The cofactor cutoff unrelated to the dyadic ratio remains unchanged. No short-window prime-pair hypothesis is established here.
