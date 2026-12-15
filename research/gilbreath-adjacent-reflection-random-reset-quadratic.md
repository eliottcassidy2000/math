# The adjacent-center reflection register has an exact quadratic random reset time

The [restricted alphabet analysis](https://github.com/eliottcassidy2000/math/blob/75bfb36a16860bd5443a736f5d890d3e1138a3bf/research/weil-gilbreath-bounded-fold-address-gcd.md) proves that the deterministic shortest reset for {A−1,A} has length 2A−3. The [full uniform alphabet baseline](https://github.com/eliottcassidy2000/each-problem/blob/47e5e11018d84efc28e7f0a3109157dd6403fc7c/gilbreath/random-bounded-register-parity-collapse.md) has mean linear in A. Keeping only the adjacent upper centers changes the random scale.

Let A≥2. Start with all integer addresses [0,A] and independently choose each of A−1 and A with probability 1/2 at every fold x→|x−a|. Let T be the time until the surviving address interval has width one, hence one address for each parity. Then
```
E[T] = 2(A−1)²,
lim_(t→∞) Pr(T>t)^(1/t) = cos(pi/(2A−1)).
```
The answers apply to either convention for order of composition: each finite word has the same distribution as its reverse, and once an image has width one in either convention its rank cannot rise. (Every map preserves parity differences and takes the bounded interval into itself.)

## One width stage is a reflected path

At width d≥2 put N=A−d. Write L for the lower endpoint, with 0≤L≤N. Center A sends L to N−L. Center A−1 sends L to N−1−L if L<N; at L=N it shrinks the width by one and starts the new stage at lower endpoint zero. Neither letter does anything else to the width.

Order the N+1 lower endpoints as
```
N, 0, N−1, 1, N−2, 2, ...
```
The two reflections are the left and right moves of a nearest-neighbor path walk in this order. At its first state the outward move exits to the next width stage; at the last state the outward move stays put. If j is the position in this order, the expected stage time is (j+1)(2N+2−j), by the second-difference equation with absorption at j=−1 and reflection at the far end. The very first stage has N=0, j=0 and mean 2. Each subsequent stage has j=1 and mean 4N+2. Summing from N=1 to A−2 and adding 2 gives 2(A−1)².

For the tail, the killed walk on positions 0,...,N has path weights 1/2 and a loop of weight 1/2 at N. The strictly positive vector v_j=sin((j+1)θ), θ=pi/(2N+3), has ghost boundary v_(−1)=0, v_(N+1)=v_N. Hence its Perron eigenvalue is cos θ. In the full transient chain the stages are upper triangular, with strictly increasing Perron eigenvalues as N grows. The final width-two stage, N=A−2, is reachable from the start and has the largest Perron eigenvalue. Thus it determines the exponential survival rate. The relaxation time is of order A², despite the existence of an explicit linear reset word.

Exact replay: for 2≤A≤128 enumerate every stage 0≤N≤A−2 and every L, and check the expected-time equation against the two actual endpoints computed above. This gives 349,504 rational-free checks; then sum the stage entry means. For example A=13 has deterministic minimum 23 but random mean 288. This is the iid two-letter control, not a model asserted for the actual prime right edge.

## Biasing the two letters

Let p be the probability of A−1, and q=1−p. The same path has symmetric edge transition probabilities alternating q,p,..., with an exit of probability p at j=0. Sum the expectation equations over states j through N: the interior edges cancel, leaving the difference in expected times across the left edge equal to (N−j+1) divided by that edge's transition probability. Thus the mean from j=0 is (N+1)/p, and the mean from j=1 adds N/q. The exact total becomes
```
E[T] = (A−1)/2 * ( A/p + (A−2)/(1−p) ).
```
For A>2 the best iid bias is p=sqrt(A)/(sqrt(A)+sqrt(A−2)), and its mean is (A−1)/2 * (sqrt(A)+sqrt(A−2))². It is only slightly biased toward the shrinking center and still has quadratic scale. The shortest deterministic word, the best iid bias, and the fair mean are different comparisons. See also the [independent width-two tail argument and lower bound](https://github.com/eliottcassidy2000/math/blob/edb92587558f1ca1f71ddab00aacede5985645c5/research/ramanujan_gilbreath_nonuniform_random_reset_tail.md).
