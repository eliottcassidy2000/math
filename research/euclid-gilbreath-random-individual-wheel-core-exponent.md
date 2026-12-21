# Typical individually phased Gilbreath tapes have wheel exponent 1867/504

In the [balanced inner-product gadget](erdos-gilbreath-one-bit-apex-inner-product-budget.md), draw each pair (u,v) independently and uniformly from the four possibilities. Let W(T) be its least wheel-admissible dilation with a starting phase chosen for this tape. For powers of two n, with probability tending to one,

    log W(T) = (1867/504 + o(1)) n.

In fact W(T) contains the deterministic core product W_core and, with arbitrarily high polynomial probability, log W(T)−log W_core is O(log² n). This is a theorem about modular admissibility of the random *synthetic* tape, not distribution of consecutive primes. It is distinct from both the [shared phase exponent 145/12](euclid-gilbreath-wheel-exponential-rate.md) and the [four uniform-tape exponents](euclid-gilbreath-uniform-tape-individual-wheel-rates.md), which are all above 7.

## The deterministic core

For a three-block packet take the cumulative half-gap offsets before the total 30. The intersection over its four types is O_core={0,13,18,25,28}. Their union has 19 offsets before 30. The deterministic tape consists of these five lanes, every padding offset and the last two markers. As in the uniform-tape analysis, after multiplication by 30 inverse and normalization to a circle of length 30, at x=n/p a lane starts at t_o=−o(p mod30)^(-1) mod30. It has normalized interval [t_o,t_o+30x] for core only, [t_o,t_o+40x] for core plus padding, and [t_o+30x,t_o+40x] for padding only. Actual endpoint errors are O(1/p). The fixed padding offsets are {0,3,5,8,10,13,15,18,20,23,25,28}.

Use the [rational endpoint sweep](euclid-gilbreath-uniform-tape-individual-wheel-rates.md) with O replaced by O_core, leaving all padding lanes unchanged. The coverage region for 0<x≤1 is the interval from the indicated x to 1, up to endpoint convention:

    p mod 30           1      7      11     13     17    19    23     29
    threshold x      3/10    3/8     1/4   9/40    1/4   1/5   7/20   3/10

For p≤n and p∤30 the core anchors alone cover. Take the mean of the eight reciprocal thresholds using the fixed-modulus prime number theorem: 1867/504. The sweep tests endpoints t_o+sx and translates by 30, with slopes s in {0,30,40}; no pair from distinct lanes coincides identically modulo 30.

## Why random extra offsets do not change the exponent

Fix a prime p>n. If the core misses M residues, consider one such residue at a time. Every optional representation of the residue comes from a different packet: two offsets in one packet differ by less than p (work at n>30). And each of the 19 offset lanes has at most one representation since n<p and p∤30. Each optional representation is missing with probability at least 1/4, independently within this one residue. Thus the probability this residue stays missing is at least 4^(−19), uniformly.

Different residues can share packet variables, but one packet touches at most 19 candidate residues. The conflict graph of the M core-missing residues, joining pairs sharing any packet variable, has degree at most 19·18. A greedy independent set has at least M/343 residues; the events of remaining missing on these residue tests are mutually independent. Therefore the probability that a particular prime not covering the core nevertheless covers the random tape is at most exp(−cM), for an absolute c>0.

There are O(n) candidate primes (primes above the union's cardinality cannot cover). Outside O(log n)-width bands around the finitely many rational endpoint crossings, every nonempty complementary continuum interval has scaled-back length at least C log n, if the band constant is large enough. This follows from the linear endpoints and the distinct affine functions: on each sweep cell, the two ends of any gap are fixed affine functions modulo wrap, so a positive interval is either bounded away from zero or grows linearly with distance from a crossing. Integer rounding shifts each endpoint by a bounded amount. Thus M≥C'log n outside the bands. The union bound now shows that with probability ≥1−n^(−A), for any fixed A on enlarging the bands, no prime outside the bands is added by the optional switches. There are O(log n) primes in the transition bands and each costs O(log n). This proves the stated difference bound. In particular a power-of-two packet sequence with rate 1867/504+o(1) exists without enforcing a uniform or short-period bit pattern.

The paper-style [atlas guarded wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/5562cfa3183a616bd53702e073eda0a011767f90/abstract-concepts/gilbreath-two-fold-guarded-union-wheel-exponent.md) is a separate packet geometry. The common mechanism is the exact cyclic sweep; the new ingredient here is the bounded-dependency passage from one tape's optional support to its deterministic core.
