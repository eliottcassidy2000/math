# Transfer an arithmetic tail minimum to a coefficient-safe cut

Let x_i=T^i(n)>0 for the shortcut Collatz map. Put A_i=3^{s_i}/2^i, where s_i counts odd inputs before i, and H=H₂(log₃2)=0.9499555…, B=log₃[(log₃2)/(1−log₃2)]/H−3/2=−0.98621…. Use unscaled natural logarithms for error terms.

The [September thin-divergence theorem](https://github.com/eliottcassidy2000/math/blob/797ddb078e144093a193a728ad87b7de005ef03a/01-canon/theorems/THM-4476-thin-divergent-orbits-reciprocal-sums-finite.md) already gives reciprocal summability and bounded normalized carry, including the general leading power scale. The [three-block ballot refinement](https://github.com/eliottcassidy2000/math/blob/7b38a14cd16502c890e604edbd7fc6f373cb99cd/research/collatz-thin-orbit-logarithmic-ballot-improvement.md) gives the endpoint count O(X^H(log X)^B log log X) on one nonrepeating segment. Combining it with the [height-tapered carry idea](https://github.com/eliottcassidy2000/math/blob/2ff3263259fbb1de42df2688b7464ca3c7bd6ded/research/collatz-local-orbit-sparsity-and-height-tapered-carry.md) gives a stronger absolute-height taper and an exact passage between the two notions of tail minimum. This does not improve the separate translate-uniform count for short intervals high up.

## 1. Uniform taper even for selected inputs

Set E(M)=M^{H−1}(log M)^B log log M for M≥e^e. On every nonrepeating positive segment, the sum of 1/x_i over any selected inputs with x_i≥M is O(E(M)), uniformly in the location and length of the segment. Indeed bound the contribution on [2^r M,2^{r+1}M) by the ballot count up to 2^{r+1}M divided by 2^r M, then sum. The geometric factor 2^{r(H−1)} absorbs the logarithmic change; since B<0, only the log-log factor even needs an upper bound, at most O((1+r)log log M). This also applies to an infinite injective orbit by increasing finite truncations.

The exact comparison between the real and coefficient marks is
```
log(x_j/x_i) − log(A_j/A_i)
  = Σ_{i≤ℓ<j, x_ℓ odd} log(1+1/(3x_ℓ)).
```
Thus on a no-drop injective segment starting at m, every missed coefficient drop lies in the corridor 0<−log(A_j/A_i)≤min((j−i)/(3m), C E(m)). The new long-horizon exponent is −0.05004447… with the displayed logarithmic saving. No uniform estimate of this type on all visits of a repeated cycle is claimed.

## 2. Move the marked seed without a large change of actual height

On a divergent orbit let i be the index of the smallest actual height in its entire future including itself, m=x_i. Such minima occur arbitrarily far along an orbit tending to infinity. There is a unique index k≥i of the minimum coefficient A_k over that tail: the bounded carry implies A_j→∞, and A_j/A_ℓ≠1 for distinct indices by the coprimality of 2 and 3. Then x_k is itself an actual future minimum, since A_j>A_k for all j>k and the normalized height x_j/A_j is nondecreasing. Moreover
```
m ≤ x_k ≤ m exp(C E(m))
  = m + O(m^H (log m)^B log log m).
```
The upper bound uses A_k≤A_i and the tapered logarithmic comparison. Hence the coefficient-safe anchors (every future prefix has multiplier ≥1) can be found in every genuine tail-minimum height window of that width. The direction is important: an actual future minimum need not give a safe coefficient cut *at the same index*.

In particular, ruling out all positive coefficient-safe seeds would rule out every divergent positive Collatz orbit: the transfer supplies one on each such orbit. Conversely, a positive coefficient-safe seed cannot eventually repeat: every positive cycle uses an odd step and has strictly contracting return coefficient (its affine offset is positive at a fixed point); many repetitions eventually put the product below the original coefficient. This is an equivalence for the escape half only, not the cycle half of Collatz.

For consecutive coefficient-safe indices k<ℓ, A_ℓ≤A_{k+1}≤(3/2)A_k, since ℓ is the first future coefficient minimum after k. Consequently their true heights are in increasing order and satisfy x_ℓ/x_k≤(3/2)exp(C E(x_k)). A hypothetical escape cannot hide all its safe cuts in widely separated geometric height bands, though this gives no bound on the time between cuts.

## 3. Preserve the logarithmic correction in the correct growth scale

On *any* nonrepeating positive segment, not just one from a coefficient-safe seed, x_i is between nA_i and K nA_i for an absolute K. This qualitative bound follows already from September; it was also independently applied to the new ballot bound [here](https://github.com/eliottcassidy2000/math/blob/598f697b27e96e73d9ea83fe6342eb8e65fab3e5/research/collatz-thin-orbit-bounded-normalized-carry.md). Inverting the endpoint count on n through x_t gives
```
max_{i≤t} A_i ≥ c_n t^(1/H) (log t)^(−B/H) (log log t)^(−1/H).
```
Indeed use X=K n max A_i as a bound for all t+1 marked heights, and substitute a sufficiently small multiple of the right side into X^H(log X)^B loglog X. The coefficient of log₂ t in the record log₂ A is 1/H, not 1/H−1. The latter loses a factor t by replacing summable carry by a linear bound. This still leaves faster escapes and nontrivial cycles unresolved.

## Structural transfer

In the [marked complement-nerve chart](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/hadamard_horned_sphere_metagraph_20261213.md), a named loop, rather than its collapsed topology, is followed across stages. Here it is a named minimum that is followed from real height to coefficient height, at a distortion paid only by the actual orbit. The transfer cannot be made from parity tapes sampled separately, and cannot identify the two minimum indices by forgetting the carry.
