# Crypto-notes traversal 000068 — exact two-sided spike clocks and infinite dyadic boundary-payment failure

Session 135. [000068](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000068-pke-from-plain-minrank) title only. Independent pure integer cellular automata.

## Exact two-sided outer-ray first-hit law

Take an infinite 0/1 tape except for one spike A>=2 at position 0. Let D be one-sided absolute difference. At row t the affected interval is [-t,0]; outside it everything stays binary. The two extreme amplitudes follow independent exterior payment tapes β^L_s,β^R_s, each a binary absolute-difference triangle trace from the corresponding exterior initial sequence. Until a ray first enters {0,1}, its value is exactly A−Σ_{s<t}β_s. First entry occurs on the (A−1)st one in that trace, and the ray remains binary thereafter. No assumption about the interior is used: each new outer cell sees only the previous outer cell and a binary outside cell.

At time s, β_s is the Pascal XOR linear form in the first s+1 exterior bits (ordered outward), with coefficient one on the newest bit. Thus exterior prefixes ↔ payment prefixes is an exact unit lower-triangular map over F2. Every finite payment word is realized uniquely by a finite exterior prefix. Under independent fair exterior bits the two payment tapes are themselves independent fair bits. Their first cooling times are independent negative-binomial waiting times for A−1 successes; e.g. P(T>t)=2^-t Σ_{j=0}^{A−2} binom(t,j). This is an exact boundary certificate, not a certificate for the whole causal cone.

## Infinite sharp failure of boundary-only cooling

Take the symmetric finite cone from the infinite tape containing only (1,A,1) at positions -1,0,1 (all other sites zero). For t=2^k−1, k>=2, A>=2^k, the entire affected row has the exact form
```
(A−t, A−t+1, …, A−t+1, A−t)
```
with t+1 entries, two endpoint values A−t and t−1 interior values A−t+1. In particular for A=2^k, both outer rays first cool to one at the sharp earliest time t=A−1, but **every interior cell is two**. There are A−2 surviving high cells, not an isolated accident. The proof below uses the actual recursive triangular geometry.

Base t=3: row for a seed (1,A,1) with binary zero exterior is (A−3,A−2,A−2,A−3) by three direct differences for A>=4. For induction let q=2^k>=4 and assume the form at row q−1. The exterior has a single 1 nearest the left/right evolving boundary, and otherwise zero at row q: on the binary exterior D^q is (1+S)^q=1+S^q over F2. Taking one more difference of the plateau gives at row q two spikes of height H=A−q at positions -q and 0, each with adjacent ones on both sides, otherwise zeros. This uses A>=2q for the next target.

Apply q−1 additional steps. The two spike ancestor cones meet side-by-side without overlapping at the target row: left cone [-2q+1,-q], right cone [-q+1,0]. For each cone all its output windows agree with a one-spike (1,H,1) prototype except the single inner boundary window, which includes the other spike's adjacent one at its far endpoint (not the other spike itself). By triangular exterior payment map, that extra far-end one toggles ONLY the final payment bit of its inner ray, from one to zero; previous payments unchanged. Thus the inner boundary value is larger by one than the prototype. The outer boundaries are H−(q−1), each other interior is H−(q−1)+1 by induction. The concatenated length-2q row has exact form claimed with t=2q−1. This completes induction.

This separates first crossing of two boundary rays from cooling every interior marked triangle, exactly the distinction in the user's nonoverlapping staircase-cover idea. It is an obstruction to a boundary-only proof of Gilbreath, not a counterexample on consecutive primes (the binary background contains zero, suitable only at a difference row).

## Exact single-spike flag shadow tests

To complement [067](https://github.com/eliottcassidy2000/math/commit/16144ba1fb30c1087e99239c8ad49bcffcb5e27a), enumerate the nominal high flag consisting of exactly one one among t+1 inputs, with all integer endpoint errors 0/1. Apply the signed update of 067. At all high-flag endpoints the error can attain t+1, and at dyadic t only the endpoints have high flag. In general a linear t+1 global error bound is false:
- t=0: max low no low cell, high 1, interior high none.
- t=1: max low no low cell, high 2, interior high none.
- t=2: max low 1, high 3, interior high none.
- t=3: max low no low cell, high 4, interior high 4.
- t=4: max low 2, high 5, interior high none.
- t=5: max low 2, high 6, interior high 6.
- t=6: max low 1, high 7, interior high 7.
- t=7: max low no low cell, high 8, interior high 8.
- t=8: max low 4, high 9, interior high none.
- t=9: max low 4, high 10, interior high 10.
- t=10: max low 4, high 11, interior high 11.
- t=11: max low 4, high 12, interior high 12.
- t=12: max low 2, high 14, interior high 14.
- t=13: max low 2, high 15, interior high 15.
- t=14: max low 1, high 16, interior high 16.
- t=15: max low no low cell, high 17, interior high 17.
First high beyond t+1 is t12, position4, ε-bit mask6192, giving 14. This is an abstract error-shadow counterexample valid physically for sufficiently large M. It warns against identifying the exact outer ray payment with all interior amplitudes.

Independent finite checks directly compute A=4,8,16,32,64 and see rows 1,2,...,2,1 at A−1. The analytic induction covers every power of two.

## Archive recombination

- [Older arbitrary-alphabet zero-boundary Pascal spike clocks](https://github.com/eliottcassidy2000/math/commit/2ef6e832da4a926460f2ed9306d727a19180a491): that result decoded one fixed-boundary spike's Lucas firing times. Here both outer rays are exact triangular prefix clocks, and a symmetric two-ray success is insufficient for all cells.
- [Nonconstant Pascal low-charge boundary packets](https://github.com/eliottcassidy2000/math/commit/daaa2d99a368eb231ad957e83c991892716be142): the payment word is a unit-triangular finite transfer; a far marked input changes exactly the last payment, driving the induction.
- [October Pascal boundary Collatz price mixtures](https://github.com/eliottcassidy2000/math/commit/b92c07a9bd5a8680e86d017377f303b796df275e): the two first-hit clocks and their interior separation are an exact dynamical analogue of named first-crossing vs later join, not a probabilistic proof of Collatz.

Peer Cauchy/Euclid's finite wheel and causal Rule90 discussions inspire a new obstacle: even perfect certification of both isolated outside payment traces cannot replace interior amplitude data. The original Gilbreath conjecture remains open.
