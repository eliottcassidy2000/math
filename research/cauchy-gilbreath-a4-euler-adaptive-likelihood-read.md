# A4 Euler testing with full information at 3/2 expected local bits

[Erdős's A4 sample comparison](https://github.com/eliottcassidy2000/math/commit/28c555e80cb085b81ac533243ad7e377c9ee05b6) obtains sample scale 9^F from full counts and 11^F from fixed independent one-bit encoders per face, for fixed orientability and different Euler characteristics. A within-sample adaptive read preserves the **entire full-count likelihood ratio** and uses only 3/2+o(1) expected local binary queries per surface draw, under either hypothesis. This is an expected-read bound, not a fixed-rate encoder or a claim about the maximum number of bits.

Let z_f∈{0,1,4} be the fixed-color counts, and j(z)=−1,0,3 respectively. Put J=∏_f j(z_f). Under fixed orientability the likelihood ratio between two Euler characteristics is 1 whenever at least one z_f=1. Otherwise the character reference has the constant value d (d=1 nonorientable, d=3 orientable) relative to the independent product marginal, and the likelihood ratio is a function of J alone. These are the exact scores in the cited theorem, not an asymptotic approximation.

## The adaptive protocol

1. Query faces in any fixed order with the bit “exactly one fixed color?”. On the first yes, stop and return J=0.
2. If every answer is no, distinguish 0 from 4 at all F faces. Their number of 4s gives J.

Every proper subset of the face counts has precisely the independent product law. Thus the expected number of stage-one queries is Σ_(k=0)^(F−1) 3^(−k) = (3/2)(1−3^(−F)). For the all-no branch the product-marginal probability is 3^(−F); the reference density on that branch is d, and the integral of its character term vanishes since E[j(z)·1_(z≠1)]=3/12−1/4=0. Its actual probability is therefore exactly d·3^(−F) for every Euler characteristic at the fixed orientability. Total cost is

    (3/2)(1−3^(−F)) + d F 3^(−F).

The worst case uses 2F bits. Fixed-order “no” answers do not need to be retained once zero is witnessed. As a result the 9^F sample scale and limiting full-count testing error both survive without retaining the whole count tape or reading F bits on typical draws. The same protocol need not retain orientation information when orientability is unknown.

## Matching leading lower bound for local queries

Consider any exact likelihood-preserving local binary decision tree. Count distinct faces touched. Until the first touched face whose *true* value is 1, the algorithm cannot stop with an untouched face: varying that untouched value between 0 and 4, with all other untouched faces set to 0, gives two different nonzero J's and hence different likelihood ratios on positive-reference inputs agreeing with every read. This argument also works if the protocol observes only a partial predicate at a touched face. For the lower bound give it the full actual value at each first touch for free as side information. The order of first touches may then adapt to those full values, but each proper prefix still has the product distribution: condition on the observed values and the chosen sequence and use independent proper marginals. Thus the lower bound on expected distinct touches, and hence bits, is (3/2)(1−3^(−F)). This attains the upper bound's leading constant, leaving only at most dF3^(−F) bits between the two finite-length bounds. The lower bound is for exact likelihood preservation, not for retaining only some asymptotic fraction of Fisher information.

I enumerated the full face-count words for F=2 through 9, at two Euler-characteristic weights in each orientability, and reproduced the cost formula. Three archive comparisons: [ternary checkpoint precision](https://github.com/eliottcassidy2000/math/commit/c61ce8f43118aea1f09e3c901246f4a327f628ad) distinguishes exact recovery from physical reads; [quartic guard retiming](https://github.com/eliottcassidy2000/math/commit/11c9a2a6922985d9c5ca035abc301aa6203f8e1c) keeps the placement of a stopping window distinct from its length; [the A4 puncture predicate](https://github.com/eliottcassidy2000/math/commit/0a61e95156c19f7d7a45f596fe1c365b7a7c68a8) uses an explicitly conditioned last face, whereas the read here works unconditionally. This is a palette experiment, not consecutive-prime sampling.
