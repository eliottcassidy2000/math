# Typical converse switching classes have a unique witness

The [dominant-type asymptotics](https://github.com/eliottcassidy2000/math/commit/6c54858c94a72fe87f2ed942b726d050d2c7b866) give the size of the two-fixed even stratum and one-fixed odd stratum among converse incidences. A second, relative rigidity estimate shows that the ordinary switching-isomorphism stabilizer is trivial for all but an exponentially small fraction of self-converse switching classes. In particular the reversing permutation, and its switch up to switching the complementary set instead, are usually unique.

There is an intrinsic difference between converse symmetry modulo switching and a genuinely self-converse representative. Put \(n=2m\) or \(2m+1\). In even size the proportion of self-converse switching classes containing **any** genuinely self-converse tournament is
\[
 \frac1{m+1}+O(e^{-c n})
\]
for some absolute \(c>0\). In odd size it is \(1-O(e^{-c n})\). The typical odd class contains exactly \(2^m\) genuinely self-converse representatives among its \(2^{2m}\) distinct labeled switchings; the same \(2^m\) count holds in the even fixed-free stratum, among \(2^{2m-1}\) switchings.

## A conditioned random tournament has no other switching-isomorphism symmetry

Fix a permitted reversing permutation \(\tau\) that is an involution, with zero, one or two fixed vertices, and fix any of its admissible correcting switches. On the tournaments for which this switch and reversal work, sampling uniformly is exactly choosing one fair orientation variable per unordered-pair orbit of \(\tau\), independently. Each orbit has size at most two. This follows from [the cycle closure equations](https://github.com/eliottcassidy2000/math/commit/c61ce8f43118aea1f09e3c901246f4a327f628ad).

Suppose an ordinary switching automorphism has permutation \(\sigma\ne1\), with \(k\ge2\) moved vertices. Its composition with the chosen reversing witness is another reversing witness, with permutation \(\tau\sigma\). The converse cycle test requires at most two fixed points for \(\tau\sigma\). Thus it suffices to test candidate \(\sigma\)'s with this property.

An unordered pair \(e\) stays in its own \(\tau\)-orbit under \(\sigma\) only if either \(\sigma e=e\) or \(\tau\sigma e=e\). A permutation fixing \(n-k\) points fixes at most \(\binom{n-k}{2}+k/2\) unordered pairs (the extra ones are transpositions). The permutation \(\tau\sigma\) fixes at most \(n/2+1\) pairs. The number \(b\) of pairs that **leave** their \(\tau\)-orbit is therefore at least
\[
 \binom n2-\binom{n-k}{2}-k/2-(n/2+1)
 \ \ge\ kn/4-k-1
 \ \ge\ kn/8
\]
for all sufficiently large \(n\).

Fix a correcting switch for \(\sigma\). For every leaving pair \(e\), its symmetry equation gives a signed equality between the two distinct \(\tau\)-orbit variables of \(e\) and \(\sigma e\). Make the multigraph of these \(b\) equations on orbit variables (ignore isolated vertices). Its maximum degree, with multiplicities counted, is at most four: an orbit has at most two source pairs and at most two images. If it has \(v\) vertices and \(d\) connected components then \(v\ge b/2\) and \(d\le v/2\). The equation rank is \(v-d\ge b/4\), or the equations can be inconsistent. Therefore the probability of this particular switched symmetry is at most \(2^{-kn/32}\).

There are at most \(n^k\) candidates \(\sigma\) and at most \(2^k\) relevant switches per candidate: at fixed vertices of \(\sigma\) all switch bits must agree, by comparing their pairs, and the common bit can be set to zero modulo the complementary switch. With no fixed vertices the \(2^k\) bound still holds. Consequently the probability of any nontrivial ordinary symmetry under this conditioned law is
\[
 \sum_{k\ge2}(2n)^k2^{-kn/32}=e^{-\Omega(n)},
\]
uniformly for every specified admissible involutory witness and switch. The identity permutation alone cannot act by a nontrivial switch fixing a complete tournament, since every pair would require equal endpoint bits.

A self-converse switching class with ordinary automorphism group of size \(a\) has \(n!/a\) labeled switching classes, each with \(a\) reversing permutations. Each labeled switching class has \(2^{n-1}\) orientation representatives and, at each representation, one correcting switch modulo complement per such permutation. So every unlabelled self-converse switching class contributes exactly \(n!\,2^{n-1}\) incidences. Euler's dominant-cycle bound suppresses all noninvolutory incidences exponentially; the conditioned estimate controls every remaining type, **including** the even fixed-free one. Passing back to a uniform class leaves the same exponential bound. Trivial ordinary stabilizer gives uniqueness of the reversing witness, since two distinct reversing witnesses would compose to an ordinary one.

## Which classes lift to ordinary self-converse tournaments?

Work outside the exponentially small exceptional set. A boundary switch \(y\in\mathbb F_2^n/\langle\mathbf1\rangle\) changes the correcting switch \(x\) to \(x+y+\tau y\), with equality modulo the global all-ones vector. A labeled representative is genuinely self-converse exactly when this expression vanishes, because \(\tau\) is the only possible reversing permutation of its switching class.

- **Even, two fixed vertices.** Their \(x\) bits are opposite by the closure equation on that pair; \(y+\tau y\) is zero at both, so no lift is possible.
- **Odd, one fixed vertex.** Adjust the global bit so that \(x\) is zero at the singleton. At each transposition the two \(x\) bits agree, and the equation leaves one \(y\) bit free. The singleton contributes one more free bit and quotienting by complement removes one, giving \(2^m\) lifts.
- **Even, no fixed vertices.** Again the two \(x\) bits agree on each transposition. There are two possible global right-hand sides, each with \(2^m\) solutions before quotienting by complement, giving \(2^m\) lifts in total.

When the ordinary switch stabilizer is trivial, these lifts are also pairwise nonisomorphic: a relabeling between any two would stabilize the labeled switching class. Finally the two even all-transposition benchmarks (two fixed, or none) have incidence ratio \(m:1\); the nonbenchmark and nonrigid parts are exponentially small. This gives the proportion stated above with exponential error.

## Atlas transfers

- [Pairwise repeated-edge budgets](https://github.com/eliottcassidy2000/math/commit/ef1b627513fbd9228a67a4105f2ef86400e165f2) count repetitions before claiming statistical savings. Here multiplicity is charged by maximum degree in the equation graph.
- [Root-star perspectives](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) separate physical signs from a marked comparison; the proof counts orbit signs before quotienting by the complementary switch.
- [Rooting versus converse at the first 42 sizes](https://github.com/eliottcassidy2000/math/blob/main/research/first-42-tournament-sizing-root-converse-burnside.md) separates ordinary and reversing actions. The fixed-point obstruction explains why switching symmetry has a different typical lift in the two parities.

These are tournament results, not assertions about the prime-difference array.
