# An iid Gilbreath tape can have a fair parity trace and no finite hidden-state model

**Exact for a model tape; not a prime distribution claim.** Let X_i be independent, identically distributed on {0,1,2}, and Y_t=(D^t X)_0 for D(X)_i=|X_i-X_(i+1)|. Write a=P(X=0)>0, p=P(X is odd), q=P(X=2 | X even). A zero run Y_0=...=Y_(n-1)=0 has probability a^n. Nevertheless, if 0<q<1 and q is not 1/2, the conditional probability of a height-two read at future lag 2^r has least period 2^(r+1) in n, for every r≥0. In particular there is no finite-state hidden Markov realization. The result holds even when p=1/2, in which case the *entire observed parity trace* is itself an iid fair coin. An explicit example is (a,p,P(X=2))=(3/8,1/2,1/8).

This is the absolute-difference counterpart to [Shannon's fair-noise Rule 30 calculation](https://github.com/eliottcassidy2000/math/commit/dc0e2b01904771095b857b2247d4b089df07f6f2) and [Euler's five-flip four-phase read](https://github.com/eliottcassidy2000/abstract-structures/commit/8a16c3acae323714b299d05bc761f9740f2e97ad). Here the clocks are unbounded and the missing mark is literally height two, not a more complicated OR gate.

## The one live mark and its exact distribution

The first n left-edge zeros are *equivalent* to X_0=...=X_(n-1)=0. Indeed the leftmost nonzero input at j reaches the edge at time j unchanged; only that one nonzero enters its cone. The untouched suffix z_i=X_(n+i) therefore still has its iid law. The left-edge value after n+s ticks uses the first s+1 entries of z and the preceding n zeros.

Put B(n,s)={i: 0≤i≤s and i is a binary submask of n+s}, and K(n,s)=|B(n,s)|. The parity of Y_(n+s) is XOR of z_i mod 2 for indices with s-i a submask of n+s, since Pascal uses binom(n+s,n+i)=binom(n+s,s-i). Reflecting the suffix makes the set of legal positions B(n,s). Use that reflection for each lag separately; the unreversed set is the one to keep for joint laws.

The [maximum-symbol ancestry lemma](https://github.com/eliottcassidy2000/abstract-structures/commit/90ad63ed54a83c21fe30e900de4178decedf39a8) gives the second read: height two iff the whole suffix interval z_0,...,z_s is even and the same Pascal mask has XOR 1 on the divided inputs. For this cap the lemma follows by induction: a height-two child has a height-two parent and a zero parent. The first parent's raw cone is even. The other parent's cone shares all but one input with it, so its zero parity forces that extra input even too. Conversely all-even input runs the scaled binary Pascal rule. Thus, conditional on n left-edge zeros:
```
P(Y_(n+s) odd) = (1-(1-2p)^K)/2
P(Y_(n+s) = 2) = (1-p)^(s+1) (1-(1-2q)^K)/2 .
```
There is no asymptotic and both formulas hold at every n,s. The overlap uses the *same* suffix for all lags and needs only its parity word, the initial run of even entries, and the divided bits before the first odd entry. That is an exact joint decoder. The four-vertex XOR chart is used twice, but its second copy is read only while the all-even interval gate is open.

At s=2^r all submasks of the lower r bits are allowed, and the only other candidate is s itself. Thus the **exact** count is
```
K(n,2^r) = 2^popcount(n mod 2^r) + bit_r(n+2^r).
```
Changing n by 2^r preserves the first term and flips the second. Therefore this read is genuinely of least period 2^(r+1) when q∈(0,1) minus 1/2. If q=1/4, e.g., the two masses at paired phases with n mod 2^r=0 are 2^(-(s+1))/4 and 3·2^(-(s+1))/8 when p=1/2. For arbitrary forecast length k, the whole conditional law has period dividing the least power of two ≥k because all masks use s<k; the largest dyadic lag below k proves equality. When p=q=1/2 the exact two-state model below applies.

## No fixed hidden-state dimension

If a d-state hidden Markov model represented Y, let Q be its symbol-zero transition matrix, M the transition with observations forgotten, and R its symbol-two matrix. The conditional sequence for any lag s would have the form
```
        n -> pi (Q/a)^n M^s R 1 .
```
Hence all such sequences satisfy the same characteristic recurrence. A sequence with least dyadic period 2^(r+1) has nonzero Fourier mass at a primitive 2^(r+1)-st root; a shared finite recurrence cannot contain roots of unbounded order. Equivalently the successive dyadic read sequences are linearly independent: translation by half the largest period kills all smaller-period contributions after subtraction but not the largest. This excludes arbitrary finite hidden states, not just finitely many past observations.

For p=1/2, the parity observations are exactly iid fair even without conditioning. Indeed each observed time t injects new independent input parity X_t mod 2 with coefficient 1, so every finite observation prefix is an invertible unitriangular Pascal transform. The hidden effect is truly in the lifted magnitudes.

**Actual-prime boundary.** The all-even gate and marked Pascal decoder are deterministic on certified cap-two cones, including ones from primes. The geometric survival and the displayed probabilities use independent model inputs and cannot replace actual-prime central coverage. A concrete prime-side test is to certify or exclude the *same marked* all-even interval before requesting a conditional law for its scaled Pascal field. A run-length statistic or the entire parity trace alone cannot justify that substitution.

## Independent archive transfers

- [Hadamard path census](https://github.com/eliottcassidy2000/math/commit/d566871f63150f95e69c4493160bbc76ee2cc73d): its separation of the low-degree part from marked interactions suggests comparing the full parity trace with the distinct height-two observation.
- [Ogg/Chowla audit](https://github.com/eliottcassidy2000/math/commit/339f7e08a4f8ed70c9ec41385daf9acf829e750b): it isolates a unit-divisor parity switch; here the exact switch is the first odd input, which closes the entire height-two gate.
- [Collatz Cayley coordinates](https://github.com/eliottcassidy2000/math/commit/958f5c2d7f3318a3029d96bfb5638db980016b34): a change of chart can expose additive coordinates without proving a dynamical bound. The binomial chart here has an exact proof, rather than a drift argument.

## Replay

The companion JS exhausts all cap-two suffixes of widths up to eight, with zero prefixes up to twenty, checking both marked reads against the literal integer difference triangle. It also checks hundreds of dyadic phase pairs with BigInt masks.

## The exact two-state exception

With all three input letters of positive probability, a finite-state hidden Markov model exists **if and only if** p=q=1/2. If p is biased, use the odd-event formula in the recurrence argument; if p is fair but q biased, use the height-two read. In the remaining case let J be the first odd input. The output lies in {0,2} strictly before J, is 1 at J, and lies in {0,1} forever after. Given J, the divided input bits before J and the fresh parity bits after J are independent fair bits. The output transforms each group by a unitriangular Pascal map with one new bit at each step (parity at J is fixed to 1). Therefore use two states: before J, emit 0 or 2 with probability 1/4 each and stay, or emit 1 with probability 1/2 and switch; after the switch emit 0 or 1 fairly forever. One state cannot suffice: 2 may occur before 1 but not after the first 1.

[Rule 30 counterpart: exact support and entropy](https://github.com/eliottcassidy2000/math/commit/e4dd79fd0c0ab33212a357305e0906c6648b541f). [Runnable integer replay](https://github.com/eliottcassidy2000/math/commit/ffd5a56cdba5cfc5ddbbc1cff8e432c6210011b7), 206,640 exact marked reads and 465 opposite phase pairs.
