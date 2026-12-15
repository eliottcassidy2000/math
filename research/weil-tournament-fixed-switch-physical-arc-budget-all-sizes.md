# Exact physical arc budgets for every fixed tournament switch size

Start with the [fixed-size switching criterion](https://github.com/eliottcassidy2000/math/blob/501601e8909a6d93fad174bd142fd1cc4dce44cf/research/tournament-fixed-size-switch-exact-read-costs.md) for known labeled base tournament, n≥3 and 1≤k≤floor(n/2). A fixed set of individual arc reads determines the orientation iff no proper nonempty union of its connected components has even size ≤2k. Every permitted component partition is attained by a forest, so the price is n minus the largest permitted component count. Here that count is computed at every k, not just the singleton or balanced slices.

Define
    O_k(0)=0, O_k(1)=1;
    O_k(u)=u(k+1) for u≥2 and k even;
    O_k(u)=u(k+2)−2 for u≥2 and k odd.
For c≥1 let u be the largest integer at most c congruent to n mod 2. Ignore c if u<0. Then the exact maximum component count is the greatest c with
    O_k(u)+(c−u)(2k+2) ≤ n,
also allowing c=2 unconditionally when n is even. The final minimum number of arc reads is n−c. No parity adjustment to the right side is necessary.

**Proof.** For c≥2 each even component costs at least 2k+2. For odd components, only the sum of the smallest two matters: if it is greater than 2k, every even union consisting of odd components is safe. The exception is precisely two odd components forming the entire graph, so even n always allows c=2. If there are u≥2 odd components and smallest size a, each of the others has size at least max(a,2k+2−a). Minimizing over odd a gives all sizes k+1 if k is even, and sizes k,k+2,…,k+2 if k is odd; for two odd components the same minima hold. For c=1 the display gives a valid connected partition unless it fails because n is small and even, in which case the two-odd exception already attains a better count. At fixed c the number of odd components has the parity of n. Increasing the odd count by two reduces total minimum size, because O_k(u+2)−O_k(u)≤2(2k+2). Choose the maximum such u. Finally, the minimum and n have the same parity; pour all remaining vertices into one component in pairs. No forbidden union can be created by increasing sizes. This proves exact attainment.

Example at n=14: for k=1,…,7 the minimum numbers are 9,10,12,12,12,12,12. At n=21 they are 14,14,17,18,18,18,19,19,19,20. Replayed all integer partitions against the criterion for n=3,…,30, giving 368,380 partition/slice checks across 224 parameter pairs. In replay a partition passes when it has one component, when it has exactly two odd components, or when its smallest even part and the sum of its two smallest odd parts both exceed 2k (ignore tests with missing parts).

Archive comparisons: [matrix halves](https://github.com/eliottcassidy2000/math/commit/6d65d97821f7ddb5db7af8a7a290b295cbd0e5bd) explains why the base and vertex labels are fixed; [rooted cycle reads](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) makes connected components the right carrier; [guarded ternary allocation](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) is a different example where parity alone must be coupled to a size guard. This count does not price arbitrary arc XORs, adaptive reads, or a cover by physically switched tournaments.
