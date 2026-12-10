# The center and joint logarithmic geometry of a totient collision

This combines [Shannon's multi-copy collision estimate](https://github.com/eliottcassidy2000/math/commit/cbee20afc207294061f2ca41f247aef5ae643ee3), [the marked Poisson spike clock](erdos50_angular_spike_marked_log_clock_20261210.md), and [Gauss's almost-sure infinite-address results](https://github.com/eliottcassidy2000/math/commit/193cb2cf2ab1d626cf7e5b3987433d598e008adc). All are for the independent-prime marked totient model, not the O(h) pointwise landing problem.

Use nonzero rational class vectors v_a and Bernoulli prime selection as in the linked collision law. Write X_i for k independent copies (k≥2), E_h for max_i||X_i−X_1||≤h, and L=log(1/h). Let A_k be a random *finite* prime set obtained by independent selection with probabilities
`P(p∈A_k)=1/[1+(p−1)^k].`
Write x(A) for its marked finite sum. Conditional on E_h:

1. The center X_1 converges in law to x(A_k).
2. There are k independent marked Poisson processes of individual tail choices on log p/L>1, each of intensity dt/t with uniform residue marks, independent of the limiting center.
3. If T_i is the first time of process i and a_i its mark, then the full pairwise record converges to
```
log(1/||X_i−X_j||)/L  →  min(T_i,T_j),
direction of X_i−X_j →  normalized v_(a_i) if T_i<T_j,
                         negative normalized v_(a_j) otherwise.
```
The T_i are independent with tail 1/u for u≥1. The orientation ordering the copies by their earliest tail prime is therefore a uniform random total order, independent of the ordered times and marks. The limiting exponents satisfy the ultrametric rule: in any triple the two smallest exponents agree. In particular the smallest pairwise exponent has tail u^(−k). These are joint results, not just the direction of the first disagreement.

## Why conditioning retains a common prefix but independent tails

Take Y=h^(-1)L^C, with C as in the multi-copy last-singleton bound. By that bound and exact injectivity of rational finite addresses, E_h can be approximated, to o(L^(−k)) in the two-stage cutoff argument, by the event that the differences are identically zero prime by prime through Y. Indeed on an empty middle range the fixed finite difference prefix must equal zero; injectivity makes all its difference indicators zero. Enlarging the empty range to Y and requiring the later differences to land in the ball costs a relative o(1) as in the cited proof. Thus this approximation transfers arbitrary bounded joint tests of the copies.

At a prime below Y, conditional on agreement the two possibilities are all choices zero or all choices one. Their relative weights are 1 and (p−1)^(−k), and the primes remain independent. These selections converge to A_k, which is almost surely finite because the probabilities are summable over p for k≥2. On the other side of Y the k raw prime sequences remain independent of this event, exactly, so the Bernoulli-to-Poisson limit holds separately in each copy, jointly with the prefix. There is negligible probability of two copies choosing the same post-Y prime (at most O_k(Σ_(p>Y)p^(−2))). As in the single-spike clock proof, uniformly conditional on any first prime P≥Y the expected sum of later terms is O(1/(P log P)). Thus each tail is its first vector plus o_P(1) times that vector's norm. The T_i have no ties; conditional on T_i<T_j by a positive gap the magnitude from copy j is smaller by a power of h. Taking the gap down to zero proves simultaneous convergence for all pairs. The scalar formula for E_h holds equally for a pairwise max event by the usual h versus h/2 squeeze, and the conditional laws agree since these events have equal asymptotics.

## Where the entire collision moment lives

Let μ denote the marked law, and define finite measures
`ν_(k,h)(dx)= L^k μ(B(x,h))^(k−1) μ(dx).`
The preceding conditional center and the total collision constant give weak convergence to the atomic measure
`Σ_(A finite) e^(−kγ) [Π_(p in A)(p−1)^(−k)] δ_(x(A)).`
Thus the collision-weighted centers collapse onto finite addresses although the original law is nonatomic and typical addresses are infinite. For k→∞ the limiting common-set law concentrates on the empty set and {2}, each with asymptotic probability one half if 2 is sampled; if 2 is omitted it concentrates on the empty set. This is a statement about a second limit of the conditional centers, not an interchange of k and h.

A small almost-sure consequence of the k=2 collision estimate alone: for μ-almost every x,
`liminf_(h↓0) log(1/μ(B(x,h)))/log log(1/h) ≥ 2.`
On log scales L_j=2^j, Markov's inequality and the O(L_j^(-2)) collision expectation make the probabilities of μ(B(x,e^(-L_j)))>L_j^(-2+ε) summable. Borel–Cantelli and monotonicity interpolate between these scales; let ε decrease to zero. This does not bound the ball mass by O(h), nor determine the pointwise extrema of the log exponent.
