# Erdős #1209: a quantitative short-clock exception in the Haar sieve

This extends [Lagrange's synchronized Haar model](https://github.com/eliottcassidy2000/math/blob/d19f16a356e0465f8af0cc5a382253d4543835c5/05-knowledge/results/lagrange_erdos1209_squarefree_fermat_shifts_haar_phases_20261212.md), and is compatible with [Nemenyi's growing integer windows](https://github.com/eliottcassidy2000/math/blob/3e250e183a8cc4802b953c9fa3524a69be4e0e63/05-knowledge/results/nemenyi_erdos1209_integer_windows_haar_transfer_20261212.md). The actual [Conjectures.io statement](https://conjectures.io/problems/erdos1209-erdos-1209-parts-iii-d) concerns one fixed integer shift; this note gives no such shift.

As in the Haar model, at every odd prime p the shift residue mod p² is independent uniform. Its eventual clock has period T_p. An active prime forbids exactly one class of times modulo T_p, and is active with probability T_p/p². Fix an integer cutoff Y and let L=log_2 Y. Put the primes p>Y with T_p≤3L that are base-2 Wieferich into the exceptional bank. Condition on both the small-prime residues and the entire exceptional bank. Let η be the surviving density of clock phases after those tests (Haar measure on the profinite time group).

**Tail bound.** Uniformly in the conditioned residues and 0<η≤1, for Y sufficiently large,
```
Pr(no surviving clock phases in density | conditioned residues)
 ≤ exp(−η L(2 log Y−3 log log Y)+O(1/log Y)).
```
In particular whenever η is bounded below, the remaining primes erase that positive density with probability at most exp(−(2η/log 2+o(1))(log Y)²). The exceptional bank is active with probability at most 3L/Y by the union bound. This flags the sole short-clock obstruction to the stronger tail estimate; it does not assert a bound on how many Wieferich primes exist.

## Proof

For a non-Wieferich prime, ord_(p²)(2)=p ord_p(2): the reduction kernel has prime order p, and equality of the orders is equivalent to 2^(p−1)≡1 mod p². Thus p divides the odd part m_p of ord_(p²)(2), and from T_p=ord_(m_p)(2) we get p | 2^T_p−1. In particular T_p>L whenever p>Y and is not Wieferich. For any given return T, at most T/L such tail primes can have that return, since their distinct product divides 2^T−1. So there are O(L) nonexceptional primes with T_p≤3L, and their total activation probability is O(L²/Y²). This is stronger than treating all primes with this short a clock as unrelated candidates.

If I_p is the activity indicator, these tests can remove at most
```
W = sum_{nonexceptional p>Y} I_p / T_p
```
of all clock phases. Overlaps only make the loss smaller; no independence of the phase sets is asserted. The I_p are independent of one another and of the conditioned residues. Use λ=L(2 log Y−3 log log Y). The log moment-generating function is bounded by the sum of (T_p/p²)(exp(λ/T_p)−1). For T_p≤3L their total activity is O(L²/Y²), and exp(λ/T_p)≤Y²/(log Y)^3, giving O(1/log Y). For T_p>3L, convexity on [0,1/(3L)] gives exp(λ/T_p)−1 ≤ (3L/T_p)(exp(λ/(3L))−1). Their total contribution is at most
```
(3L/Y)(exp(λ/(3L))−1) = O(Y^(−1/3)).
```
Here sum_{p>Y}1/p²≤1/Y. Finite-bank bounds pass to the infinite bank by monotone convergence. Markov's inequality for exp(λW) now gives the claim because erasing all remaining density requires W≥η. If the exceptional residues are not read, the probability that any is active is at most 3L sum_{p>Y}1/p²≤3L/Y.

## Scale check: there is already a small atom at zero

The seven-prime covering construction is not new; see [Yi Yu's square-divisibility covers](https://zenodo.org/records/24704492). In the eventual Haar clock one can count the contribution of exactly that bank. For p=(3,5,17,257,65537,641,6700417) the exact periods are (2,4,8,16,32,64,64) and starts (1,2,3,4,5,6,6), verified by iterating x↦x² mod p². Their potential phase masses sum to one. Consequently covering requires each clock to be active and all forbidden classes to be disjoint. Starting from period two, each successive period up to 32 selects one of two halves of the remaining class, and the final two labelled clocks must split the last two classes in either order. Exactly 64 assignments of the seven local residues therefore cover, giving a rigorous lower bound of
```
Pr(D=0) ≥ 64/(2^64−1)^2 ≈ 1.881×10^(−37)
```
in the odd-prime Haar model. This is the contribution of one specified bank, not an estimate of the full atom.

The probability result controls random residue configurations. It cannot be substituted for a bound on large square factors of a single ordinary integer's translates.
