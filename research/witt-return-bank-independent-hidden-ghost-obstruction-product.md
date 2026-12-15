# Every hidden ghost has its own obstruction in a prime-power-reaching return bank

The [prime-square example](https://github.com/eliottcassidy2000/math/blob/6b6d8e92fb5e5e546e5c8726e3ccb0bc76a98949/research/witt-all-prime-square-returns-hide-any-squarefree-ghost.md) moved a one-coordinate obstruction from 1 to a prescribed squarefree index. Here is the full joint classification, for arbitrary extra mixed anchors as well as unequal prime-power depths. We work additively with signed integer big Witt necklaces.

## The exact descent criterion

Let A be a set of anchor lengths, U the upward divisibility closure of A, and S=N_{>0} minus U. Assume U contains a power of every prime. Let R be the group of report families (F_a X)_a in W(Z) which each lift integrally and agree on all least common returns. Denote the common visible ghosts by G(n) for n in U. They are well defined by consistency. Whenever n and n/p are both visible, they obey G(n)≡G(n/p) mod p^v_p(n): an anchor dividing n/p divides both, so the separate integral lift to that anchor certifies the congruence.

For a hidden s and a prime p, extend the p-ray from s to its first visible index t=sp^k. Define
```
r_(s,p) = G(t) mod p^(v_p(s)+1).
```
This can also be read from *any* later visible index of the same ray. Put
```
Q_s = (product_p Z/p^(v_p(s)+1) Z) / diag(Z).
```
Then
```
R / im(W(Z) → R)  ≅  product_(s in S) Q_s,
```
via the rows r_s. In particular *all* hidden ghost heights, not just the first, give a necessary and sufficient coordinatewise boundedness test for descent; one does not need a uniform bound independent of s.

**Kernel.** An integral lift must have G(s) congruent to r_(s,p) for every p, by chaining adjacent ghost congruences from the first visible index. If each row r_s has an integer representative x_s, put G(s)=x_s. For a ghost edge n→n/p with n hidden, the lower index is also hidden, and both representatives read the same visible endpoint and agree mod p^v_p(n). If n is visible and n/p hidden, n itself is the first visible index on that ray, so the edge also works. The both-visible case was already checked. The full ghost congruences characterize the image of W(Z) (or use Möbius inversion of the necklace coordinates). Each x_s is unique as a common integer representative, since every prime gives a congruence. Finite subbanks always glue by the existing [LCM signed projectors](https://github.com/eliottcassidy2000/math/blob/04523985285c3dc5f4eadba05695633940a05fa3/research/mc3-all-anchors-signed-gluing-by-lcm-projectors.md). If for each fixed s all finite subbanks admit lifts with G(s) in some bounded interval depending only on s, a single integer occurs cofinally on an increasing exhaustion of the bank. Every prime-ray endpoint is eventually certified, so this integer realizes the s-row. The lifts or bounds for different s need not have been chosen jointly; the kernel argument supplies that joint conclusion.

**Surjectivity, despite local correlations.** Start with completely arbitrary classes in Q_s and choose representatives r_s in increasing order of s. If p divides s, impose
```
r_(s,p) ≡ r_(s/p,p) mod p^v_p(s).
```
The lower index is already chosen. An integer translation of the whole new row does not change its class; a single translation satisfying all the finitely many conditions exists by CRT. Thus local coupling of adjacent rows does not impose a relation between their quotient classes.

Now assign hidden G(s) in the profinite integers with the chosen component residues. For every visible n in increasing order, impose the congruences G(n)≡G(n/p) mod p^v_p(n), using the p-component when its predecessor is hidden. Choose the least nonnegative solution, hence G(n)<n. This constructs a profinite ghost list. A first visible endpoint along a p-ray reads its preceding component precisely at the preceding row's assigned modulus, and all lower hidden rows agree at their precisions. Therefore the bank induces the prescribed classes. Every visible return is an integer necklace: its coefficients by Möbius inversion are rational and p-adically integral at all primes. Each has a separate **integer** preimage: for length j the least allowable gcd d with the anchor a is the product of p^v_p(a) over p|gcd(a,j). It occurs at source length jd and divides all other allowable gcds. The existence of a profinite preimage implies divisibility of the target coefficient by d, which suffices for an integer preimage, one source cycle per length. Equal least common returns follow from the profinite lift. This proves surjectivity.

## What to measure

* All prime-square anchors leave squarefree s hidden. The factor for s is the depth-one first-ghost quotient away from primes dividing s, and uses depth two at those dividing s. The all-prime bank has only s=1. For unequal anchors p^e_p, hidden s are exactly those with v_p(s)<e_p for every p. Extra mixed anchors just delete their upward closures from S.
* A finite bank of named *ghost height* checks cannot suffice if S is infinite: choose an omitted row, prescribe a nontrivial quotient class there, and zero classes elsewhere. In fact choose the hidden ghosts all zero except at that omitted s, whose components are 0 for primes dividing 2s and −1/2 elsewhere. It meets all incoming congruences. Any outgoing edge into a still-hidden row can be met by an ordinary integer at that row using CRT in increasing order (rather than insist that all other hidden ghosts be identically zero). This yields exactly one nonintegral ghost in the profinite lift and forces the obstruction at s; all other hidden rows in this profile are integrally realizable. For the sharp necessity of individual height tests one can instead use the product classification directly for solvability of the other rows.
* At one prime the raw hidden reads are not independent. For each p-primitive u, the observed residues on u,up,… up to the visible wall are successive truncations of a single residue. A finite selection of reads along this ray has exactly p^(1+max v_p(s)) possible outcomes. Different rays are independent. It is only after dividing out independent **integer shifts of each hidden row** that the cross-prime obstruction has a product decomposition.
* For each Q_s, the [mixed-depth order formula](https://github.com/eliottcassidy2000/math/blob/f797a36e6db720826e2ab044e085c941142d0d42/research/witt-marked-necklace-depth-and-torsion-amplification.md) applies at depths k_p=v_p(s)+1. Finite order of the whole defect means the coordinate orders have a common finite multiple, not merely that each coordinate is torsion.

A finite CRT replay tested 31146 visible congruences in 50 unequal-depth banks with mixed anchors. The theorem and its necessity are not bounded by that replay.

## Source transfer and archive inputs

The released terminal jet comparison has [one explicitly identified translation fiber](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1a69138f57f8c0a19d1688dac23b9ebbd560e160/sources/project11-roth-constant-translation-fiber-in-terminal-jet-bank.md). The lesson here is narrower and checkable: first trace the actual chart coverage, then name every direction not covered. A pivot test that only monitors one coordinate works for a one-coordinate complement, not for an arbitrary projection. No identification of the source donor ring with integer Witt necklaces is assumed.

Three archive routes: [ramified Pisano](https://github.com/eliottcassidy2000/math/commit/e006bb6c57f4ff2f3e251c8cdc893a48785910a0) distinguishes a missing carry from a missing sign; [graceful contraction](https://github.com/eliottcassidy2000/math/commit/ac68690b63eaee4da8683028a52d03b64c0f8000) finds a loss only after identifying the exact seam; the [A203069 prime-square transposition](https://github.com/eliottcassidy2000/translations/blob/9d0c5ab634747c71bc6b363055048d172fb752db/additive-seam/a203069-prime-square-hall-witness.md) changes 36 named kernels while the optimum stays fixed. All three are reasons to index by the actual hidden coordinate, not by a total or a best numeric score.
