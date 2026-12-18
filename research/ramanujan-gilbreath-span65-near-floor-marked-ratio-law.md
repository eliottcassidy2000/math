# Inside the shared clock: the span-65 floor-ratio law

Use the [pinned small-wheel setting](https://github.com/eliottcassidy2000/math/blob/6689ad9bb0f79f90b3c00d8b896ced4cdf421f24/research/littlewood-gilbreath-span65-low-weight-tail-dependence.md), and let Z_+, Z_- be the nonnegative log-excesses above the conditioned floors. The [two-clock survival law](https://github.com/eliottcassidy2000/abstract-structures/blob/3f8244ce580199a4284a280f13cb3c43ffd622c9/abstract-concepts/gilbreath-span65-conditioned-floor-two-clock-limit.md) sees a shared-clock mass 29/71 at equal log-log scale. The ordinary ratio of the *log-excesses* resolves that mass into three pieces. Condition on both Z_±≤ε, and let ε→0 after the spacing limit. Then on the compactified interval [0,∞],
     
    Z_+/Z_-  ⇒  (21 δ_0 + 3 δ_(1/2) + 23 δ_1 + 3 δ_2 + 21 δ_∞)/71.
     
On the atom at 1 the actual orientation comparison is decided by a later prime; its two directions still have limiting frequency 1/2 each within that case.

## One mark dominates the excess

Set R=1/ε. The avoidance bank through R is asymptotically equivalent, in conditional probability, to the event that both excesses are ≤ε. In fact the latter implies avoidance through R/2, and the conditional expected contribution above R is O(1/(R log R)). The ratio of the two avoidance probabilities tends to 1 by the [Mertens product](https://math.colgate.edu/~integers/graham17/graham17.pdf) with the absolutely convergent correction from replacing (1−1/p)^71 by (1−71/p). Thus the symmetric difference is little-o of the bank's probability.

Above R, prime residues are independent under the limiting CRT measure. Let Q be the first prime with a collision address in either order. It is almost surely finite by divergence of the sum of reciprocal primes. Conditional on Q=q, the winning address is uniform among the 71, and the primes beyond q keep their independent laws. If m_±(d) are the multiplicities of this address, the two contributions at q are log(1+m_±(d)/(q−16)); later contributions in each coordinate have conditional mean O(1/(q log q)). Consequently q Z_±−m_±(d) tends to 0 in probability uniformly as R→∞. Every address hits at least one orientation, so taking the extended ratio is continuous at its limiting pair of multiplicities. In the spacing-limit formulation one can first truncate prime coordinates; the same O(1/(q log q)) tail bound follows by counting exceptional residue progressions as in the pinned-bank proof. Truncation and Markov yield the CRT laws for bounded continuous ratio tests. No independence between the two orientations at the same prime is assumed.

There are 21 plus-only and 21 minus-only addresses. Among the 29 shared addresses the multiplicity ratio is 1 at 23 addresses, and 1/2 and 2 at 3 addresses each. For plus/minus respectively the 1/2 addresses are −27,−15,12, and the opposite addresses give 2. Replay:
     
    const A=[0,2,15,18,29,32,54,65],B=[0,2,14,20,27,33,54,65],m=new Map();
    for(const x of A)for(const y of B)m.set(x-y,(m.get(x-y)||0)+1);
    const hist={};
    for(const d of new Set([...m.keys(),...[...m.keys()].map(x=>-x)])){
      const a=m.get(d)||0,b=m.get(-d)||0,t=a/b;
      hist[t]=(hist[t]||0)+1;
    }
    console.log(hist); // {0:21,1:23,2:3,0.5:3,Infinity:21}

## The first later asymmetric address breaks an equal mark

At any of the 23 equal addresses the two local log factors cancel *exactly* in Z_+−Z_-. There are 48 asymmetric addresses, including all 42 private ones. Conditional on Q and an equal first address, the first later asymmetric prime Q' exists almost surely, and its winning address is uniform among those 48. By reflection there are 24 positive and 24 negative first contributions. As above, the expected absolute tail after Q' is O(1/(Q' log Q')), while the nonzero difference at Q' has magnitude at least a constant times 1/Q'. Its sign therefore decides with probability tending to one. More precisely, conditional on Q=q and the equal mark, log(log Q'/log q) converges as q→∞ to an exponential of rate 48, by the same Mertens avoidance product. This later clock is necessary only for the fine comparison, not for the leading ratio atom.

The separation between an apparent tie and the mark that resolves it is analogous to the different [Collatz–aliquot phase seams](https://github.com/eliottcassidy2000/math/blob/1c57c70210b839d62119fe159971ed117902d7a7/research/aliquot-collatz-shadow-prime-rays-and-phase-seams.md): sharing a chart is weaker than sharing the quantity of interest. Here the preserved mark is the multiplicity pair, not merely the first active prime. These distribution statements are about local marked-site weights, not observed runs of consecutive primes or exact atoms of the unscaled ratio.

AI-assisted research.
