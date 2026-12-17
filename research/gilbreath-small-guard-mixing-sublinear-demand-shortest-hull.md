# Small guards break the linear budget on the shortest high-modulus hull

For the [sharp five-gram hull of length 4M+1242](https://github.com/eliottcassidy2000/math/blob/8689208f20ee9f145b8b144326f138a0c204e422/research/littlewood-gilbreath-fivegram-sharp-hull-high-modulus.md), the [all-larger-than-hull restriction](https://github.com/eliottcassidy2000/abstract-structures/blob/90078eca8ce4fea51d364dbfc26a3054ccae2bd9/research/gilbreath-high-modulus-disjoint-hull-guard-frontier.md) gives a linear guard budget and a sharp seven-guard translation tradeoff. If smaller guard primes are allowed, **keep that same shortest hull and any fixed admissible phase modulo Q=31#**. There is a completion with at most **(4 exp(−γ)+o(1)) M/log M** additional distinct guard primes. In particular the old linear bulk is not a lower bound once guard size is unrestricted. The statement only forces unwanted positions composite while retaining admissibility of the wanted positions.

## A conditioned wheel average with the usual Mertens main term

Write L=4M+1243 for the number of integer sites in the entire hull, and S for its at most 32 required offsets. For each prime 31<p≤y independently choose a start residue uniformly from those that avoid every member of S. This pool is nonempty. Write r_p for the number of residue classes of S modulo p, and let B_p be those classes in the *offset* variable a. If a lies in B_p, the conditional survival probability at p is one; otherwise it is g_p=1−1/(p−r_p). Thus it is
`g_p (1 + 1_{a in B_p}/(p−r_p−1))`.
For each squarefree product d of the new primes there are exactly the product of r_p residue classes in the intersection, by CRT. In the length-L interval, additionally holding the base Q phase, their count is
`L * (φ(Q)/Q) * product_{p|d}(r_p/p) + O(φ(Q) * product_{p|d} r_p)`.
Expand the independent survival probabilities and sum this formula. The local main term simplifies **exactly**:
`g_p (1 + r_p/[p(p−r_p−1)]) = 1−1/p`.
Consequently the expected number of surviving offsets in the whole hull is
`L * product_{p≤y}(1−1/p) + O_Q(product_{31<p≤y}(1+(r_p−1)/(p−r_p)))`.
There are no digit-independence assumptions across offsets: only the choices of start residue at distinct primes are independent, then the CRT fixes one common start.

The error product is O((log y)^31), uniformly in S: the logarithm of each factor is at most 31/p+O(1/p²), with an absolute constant since r_p≤32 and p≥37. Use [Mertens' second and third theorems](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/) for this error bound and the main term. Set y=floor(L/(log L)^2). There are at most y=o(L/log L) small guard primes, and the expected survivor count is (exp(−γ)+o(1))L/log L. Choose one collection of residues at or below the mean. Equivalently, choose greedily by conditional expectations, minimizing the expected number of remaining survivors at each prime. For each surviving unwanted site inside either tape, use one new distinct prime larger than the hull; it cannot hit any wanted offset and covers the named site by CRT. Taking the final start large enough that divisibility witnesses are proper makes every unwanted site composite. This yields the stated guard bound, since L=4M+O(1).

This does not optimize the unrestricted guard count, bound the least valid start after the guards are installed, or give any Cramér-scale statement. The 32 required linear forms are admissible (every introduced prime avoids them, all other primes above 31 are too large to be covered), not certified prime. Dickson would still be needed to conclude a pair from this progression.
