# Exact sampled gap census for interval-generator verifiers

[Euler's Apéry census](https://github.com/eliottcassidy2000/math/blob/7feb006c926ef9dd54440cd0a1ce6c14e53f54c6/research/shared-anti-hadamard-verifier-transient-apery-census.md) counts all missed levels of the exact-level monoid S=⟨q,…,q+D⟩, q≥2 and D≥1. The [Fibonacci parity readout](https://github.com/eliottcassidy2000/math/blob/172a7e49dc54e2e27aefce733ede1620dc0445c3/research/heraclitus-alternating-fibonacci-greedy-defect-and-parity-onset.md) uses residue sampling to locate when a fixed fault budget stabilizes. The interval monoid allows the count *and* the last missed level of any arithmetic sample to be computed without enumerating the transient. This reads a property distinct from [the reflection/double-gap decomposition](https://github.com/eliottcassidy2000/abstract-structures/blob/6c97e49ad150c6c7919324c9dff6613a48ba24d0/abstract-concepts/interval-verifier-reflection-double-gap-rectangle.md).

Write a=ceil((q−1)/D). The gap rows are
```
   [ j(q+D)+1 , (j+1)q−1 ],       0≤j<a.
```
A gap in row j is jq+r with 0≤r<q and r>jD. Fix a modulus m≥1 and residue 0≤u<m. The count in row j is
```
 f_j = floor(((j+1)q−1−u)/m) − floor((j(q+D)−u)/m).
```
The count and endpoint can be evaluated in two ways. [Hardy independently obtained the Euclidean method](https://github.com/eliottcassidy2000/math/blob/be47cf4a1e2fe32579f4381d34fc0741096ffda6/research/hardy-multicover-sampled-gaps-euclidean-floor-sums.md) and also treated general two-generator monoids; the strip formulas and closed parity imbalance below are complementary.

**Small-stride arithmetic strips.** Split rows into i mod m, with 0≤i<min(a,m). Put L_i=1+floor((a−1−i)/m). Then f_(i+mt)=f_i−Dt. The strip total is L_i f_i−D L_i(L_i−1)/2. If f_i>0, its last live row has t=min(L_i−1,floor((f_i−1)/D)); floor the row's top down to residue u. Taking the largest strip endpoint and summing strip counts takes O(min(a,m)) arithmetic operations.

**Euclidean floor sums.** Put T(N,A,B;m)=Σ_(0≤j<N) floor((Aj+B)/m). The prefix count through the first N rows is T(N,q,q−1−u;m)−T(N,q+D,−u;m). Strip off the integer quotients of A/m and B/m (floor, also for negative B), adding floor(A/m)·N(N−1)/2+floor(B/m)·N. With the remainders now 0≤A,B<m, return zero for N=0 or A=0, or put Y=floor((A(N−1)+B)/m). Count each integer level y=1,…,Y from its first contributing j=ceil((my−B)/A); the residual sum is
```
 N Y − T(Y,m,m−B+A−1;A).
```
After reduction this follows a Euclidean denominator recursion. The total therefore costs O(1+log m) arithmetic operations. If positive, binary search for the first prefix with the full count; its final row contains the last sampled gap, which is the top of that row rounded down to residue u. This costs O((1+log m)(1+log a)) arithmetic operations. The costs count arithmetic operations on integers, not unit-cost bit complexity. When the sampled levels start at u+lm for l>0, remove the gaps below that starting level with a prefix and at most one partial row. In particular m=2,u=(e+1) mod2 locates the last positive defect in a fixed singleton fault budget B(2t+e+1).

**Closed parity imbalance.** Number of odd gaps minus number of even gaps is
```
                         D even     D odd
       q even              a        ceil(a/2)
       q odd               0        floor(a/2).
```
Each gap row has length q−1−jD. Only odd-length rows contribute, and each contributing row starts odd: check the parity of j(q+D)+1 in the four cases. More generally residues modulo m differ in their total counts by at most a, since each row is an interval and contributes counts differing by at most one. For example q=131072,D=65536 gives 98,304 odd and 98,302 even gaps, with endpoints 262143 and 262142. These are exact locations and counts of positive defect, not estimates of its height.

Replay: for q=2,…,65, D=1,…,q+2, enumerate jq+r with 0≤j<a and jD<r<q. For every modulus 1,…,11 and every residue, compare brute-force count and last gap to both algorithms. All 149,952 sampled cases agree, including empty samples. Check the parity table separately for all 2,272 pairs (q,D).