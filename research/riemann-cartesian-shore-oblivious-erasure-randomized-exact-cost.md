# Exact privately randomized one-oblivious-erasure price for equal Cartesian shores

A different continuation of [Neményi's sharp worst-case live/offline fee ratio](https://github.com/eliottcassidy2000/math/blob/6d09c94dc833cfa81c0add2bf78268258793bf33/research/nemenyi-jordan-heterogeneous-cartesian-shores-offline-transversal-and-sharp-gap.md), motivated by [Hadamard's private randomness circle work](https://github.com/eliottcassidy2000/math/blob/9ca34c48234a0d05afa322c1a69cdaf295775242/research/hadamard-circular-two-oblivious-erasures-general-thin-slack-law.md).

There are m>=2 equal shores of k distinct names. Each register chooses d names from each shore, 1<=d<=k, with every Cartesian choice present. Demand is d-fold coverage. The one announced erasure is fixed *before* private random coins. No silent lies. Put a=k-d. Then the exact zero-error minimax expected attempts are

    k + [k + a(a-1)/2 + ad]/(mk).

In particular for d=2 and k>=2 this is k+[(k+1)/2−1/k]/m; the deterministic online worst-case is 2k−1 (if k>=2), counting both successes and erasure. For any d, deterministic attempts =d+a ceil((d+1)/d)+1 =2k-d+1.

## Matching strategy

Choose a uniform shore and a uniform order of its k names. Without a failure on it, finish in k attempts. If the erased name appears after j successful queries, then either discard that shore and complete another (total successes k+j), or, for d>=2, finish the damaged shore and obtain one unit from another at cost (k−1)+(a+1)=k+a. Choose the cheaper. For d=1 the first option is already cheapest because j<=a. Thus total attempts after that failure is k+1+min(j,a). The erased name is outside the chosen shore with probability 1−1/m, otherwise j is uniform in 0..k−1. Summing min(j,a) gives a(a−1)/2+ad. This achieves the claimed cost for every fixed erasure individually, and zero failures cost k.

## Lower bound against any private randomized adaptive strategy

Use the uniform random erased name distribution, independent of strategy. Fix the strategy's random coins: its success-only path is deterministic, of length L, and reaches d-fold coverage (L>=k); if it continues past first cover, truncate without harm. Let b_i be the number of queries to shore i on that path.

If erasure happens at a name on this path, with j earlier successes in that same shore, the final number of successes is at least k+min(j,a). Indeed if coverage is obtained by a complete shore it cannot be the erased one, so at least k+j successes are needed. If no shore is complete, at least two shores have positive useful contribution, since each individual capacity is d and the demand is d. Each pays fee a and together they contribute >=d, so successes >=d+2a=k+a. This also covers a=0. Therefore the expected attempts for the fixed coins are at least

    [(mk-L)L+L(k+1)+sum_i S(b_i)]/(mk),
    S(b)=sum_{j=0}^{b-1}min(j,a).

We have sum_i S(b_i)>=S(k). If one b_i=k, immediate; otherwise let H be the nonempty set of positive-contribution shores, b_i=a+c_i with c_i>0. Then sum_{H} c_i>=d, and
    S(a+c_i)=a(a−1)/2+a c_i,
so the sum is at least a(a−1)/2+ad=S(k). Subtracting the proposed numerator mk*k+k+S(k) from the lower numerator gives
    (mk−L)(L−k)+(L−k)+(sum S(b_i)−S(k))>=0.
Averaging over the private coins proves the minimax lower bound. The online-adversarial model instead permits selecting an erased name after seeing the reader's first successes; these are genuinely different budgets.

Exact integer expectation recursion verified every m=2..4,k=1..7,d=1..k, 84 parameter triples /19,894 memoized states. For each next queried name, multiply its immediate cost by remaining possible erased names, then add the optimal post-failure continuation and success-path weighted continuation. This checks an unrestricted adaptive strategy, not merely the indicated random order.

## Archive routes

- [One-shared-flag randomized erasure cliff](https://github.com/eliottcassidy2000/math/blob/723e02d80238975cec912227dbdc129989a231fe/research/sunflower-one-shared-flag-one-erasure-randomized-cliff.md): after the single erased name is seen, the residual problem is noiseless; there the shared flag can replace private petals, here the two activated shores can replace a complete one.
- [Granville dyadic apex period-paired order statistics](https://github.com/eliottcassidy2000/math/commit/75d1c0d780589edfc9aef2360454bd7b4fe2f9f6): the ordered position within the shared period matters, not just a marginal phase count. Here j is exactly the named position of erasure, so the clipped arithmetic sum is essential.
- [THM-5127 heat flow / W-polynomial of a tournament](https://github.com/eliottcassidy2000/math/blob/ba0e6dec50d9ae9275d6c32f05bcf16974b8d5ea/01-canon/theorems/THM-5127-heat-flow-reading-of-the-w-polynomial-tilted-ensemble-mean-and-the-mod-four-quadratic-form-law-of-a-vertex-cube.md): ensemble means differ from worst-case arc patterns. Here an exact uniform named-erasure ensemble provides a matching lower bound; no assumption of independent arc noise is needed.

This does not establish an expected cost for arbitrary silent adversarial lies, nor an arithmetic adjacency result.
