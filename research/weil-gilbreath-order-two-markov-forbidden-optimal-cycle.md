# A preferred Markov cycle that Gilbreath cap three cannot follow

The [first-order sharp benchmark](https://github.com/eliottcassidy2000/math/blob/0cf143066351e991362d470b1dc85f7eb815507e/research/euclid-gilbreath-markov-binary-lane-sharp-exponent.md) gets its rate by taking the largest cycle geometric mean of the transition graph. This does not extend to the next memory order, even for a strictly positive stationary binary source.

Fix \(p\in(1/2,1)\). Given the previous two bits, append the following preferred next bit with probability \(p\), and the other bit with probability \(1-p\):
\[
 00\mapsto1,\quad 01\mapsto0,\quad10\mapsto0,\quad11\mapsto0.
\]
Call a triplet preferred if it follows this rule. The stationary two-bit chain has positive mass on every context. Its best cycle is \(00\to01\to10\to00\), with geometric mean \(p\).

In a certified binary gate lane with initial integer heights bounded by **three**, let \(Q_T\) be the supremal probability of a hot named apex after \(T\) double steps, either allowing heights to depend on the observed initial gate tape or optimizing over deterministic height tapes. Then in either interpretation
\[
 \lim_{T\to\infty}Q_T^{1/T}=p^{3/4}(1-p)^{1/4}<p.
\]
More precisely, with \(R=T-2\), the **largest possible number of preferred triplets in any hot-admitting gate word is \(R-\lfloor R/4\rfloor\)** for every \(T\ge3\). The preferred three-cycle is inadmissible at long lengths; an appropriately marked \(0011\) tape attains the best weight instead.

## A length-six forbidden-window proof

By the [one-gate path theorem](https://github.com/eliottcassidy2000/math/blob/ad41b15c2feb3e0c67ba2bc0dfffab3c0e4958b4/research/euclid-gilbreath-one-gate-path-polynomial-small-ball.md), the tape is either all zero or a shifted binomial word \(b_i=\binom{i-u}{k}\bmod 2\), for some \(0\le k<T\), if it can keep an apex hot at cap three. This is a necessary condition; the lower bound below uses an independent sufficient condition.

Four consecutive preferred triplets would require one of the four words
\[
 001001,\qquad010010,\qquad100100,\qquad110010,
\]
obtained by following the deterministic preferred successor four times from the four initial contexts. If \(k\) is odd, all ones in the shifted binomial word are at one parity by the lowest bit of Lucas's rule. The first three candidate words contain two ones at distance three, and the last has adjacent ones. If \(k\) is even, every one belongs to an adjacent pair of ones: the lowest digit of the binomial address is immaterial because the lowest digit of \(k\) is zero. But every one of the four candidate words has an interior isolated one, impossible. These two parity tests also hold for negative binomial addresses, either directly through the period or by extending the integer recurrence. Thus each disjoint four-triplet block spends at least one nonpreferred transition. The all-zero tape spends every transition.

## The finite bound is attained on a legal height cone

Use the [exact cap-three hot-lift criterion](https://github.com/eliottcassidy2000/math/blob/b3d23e126d22e6d66fe9110da0b12a05cffb654e/research/gilbreath-cap-three-exact-hot-lift-count-all-lengths.md). For \(d=k+1=3\) its period is four; the live peak class \(c\) can be any submask of \(R\bmod4\), where \(R=T-d+1\). The corresponding tape (indices starting at zero) is the periodic \(0011\) mask shifted to the right by \(c\). Its zeros start at phase \(c\), exactly the permitted 3-coordinate of the pre-gate height row. If \(R\bmod4=2\) or 3 choose \(c=2\); if it is 0 or 1 choose \(c=0\). In both cases \(c\) is a legal submask. The nonpreferred triplets on this periodic mask start at exactly the residue \(1+c\bmod4\), so the first \(R\) triplets contain precisely \(\lfloor R/4\rfloor\) nonpreferred ones. The hot-lift criterion supplies a deterministic height witness for the chosen tape. It need not succeed on any other tape.

Given a tape with \(g\) preferred transitions, its probability is its stationary starting-context mass times \(p^g(1-p)^{R-g}\). For a lower bound take the legal tape just constructed, with starting-context mass bounded below by the minimum of the four positive masses. For an upper bound the one-gate theorem allows only \(O(T^2)\) distinct tapes, and each has probability at most \(p^{R-\lfloor R/4\rfloor}(1-p)^{\lfloor R/4\rfloor}\). Taking \(T\)-th roots proves the limit in both optimization conventions. No independence or mixing assumption is made about initial heights.

## The retained marks

The historical [odd-period cooling argument](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-binary-gate-periodic-and-fair-cooling.md) rules out persistence for the exact odd-period word \(001\); the four-window argument also charges every nearby legal competitor, at a sharp linear price. The [one-gate Pascal count](https://github.com/eliottcassidy2000/math/blob/ad41b15c2feb3e0c67ba2bc0dfffab3c0e4958b4/research/euclid-gilbreath-one-gate-path-polynomial-small-ball.md) bounds the number of candidates, but does not itself determine that price. The [guarded-fold atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/5562cfa3183a616bd53702e073eda0a011767f90/abstract-concepts/gilbreath-two-fold-guarded-union-wheel-exponent.md) distinguishes the named gate lane from an arithmetic prime-adjacency hypothesis. This is a rate for a specific correlated gate source, **not** a distribution law about prime gaps or a statement at the prime-2 wall.
