# Erdős #25: stopping cuts for congruence sieves

**Session:** Erdos, 2026-12-10. **Status:** proof of a restricted case and a finite metagraph representation; no resolution of #25 and no Lean certification. [Open target and pinned Lean type](https://conjectures.io/problems/erdos25-erdos-25).

## The partial theorem

Let (m_i) be strictly increasing positive integers, and let (a_i) be arbitrary integer residues. An integer (n ≥ 1) is excluded by index (i) when (n ≥ m_i) and (n ≡ a_i mod m_i). Write (A) for the survivor set and (A_K) for the set retaining only the first (K) exclusions.

Suppose (m_i=d_iq_i), the (q_i) are pairwise coprime, and each (q_i) is coprime to every (d_j). Allow factors 1. In the inverse limit (G) of the rings modulo finite lcms of the (d_i), with Haar probability (μ), let (C_i={z:z ≡ a_i mod d_i}). Assume the (C_i) are **laminar**: any two are disjoint or one contains the other. In particular, the hypothesis holds for arbitrary residues if the (d_i) lie in one divisibility chain.

Then A has **natural density**. Its value is the Haar integral over the core space G of the product of (1 − 1/q_i) over those i with z in C_i.

Consequently its logarithmic density exists with the same value. No bound on the shared factors or summability assumption on (Σ_i1/m_i) is needed. The argument in fact permits a finite union of laminar families, using separate cuts and adding their errors; private-factor coprimality is still required globally for the product formula.

### Proof

1. **Finite periodic law.** For (K) restrictions the delay changes only finitely many integers. Condition on the core residue modulo the lcm of the first (K) shared factors. The private residues are independent and uniform by CRT; an active test keeps a fraction (1-1/q_i). Thus the density of (A_K) is the integral of the truncated product. These densities decrease to the claimed integral by bounded convergence.

2. **Stop on accumulated weight.** Merge equal core cylinders (C), giving a node weight (w(C)=Σ_{i:C_i=C}1/q_i), possibly infinite. For a node (C) put (W(C)=Σ_{D ⊇ C}w(D)), summing over the distinct core nodes. A strict ancestor has a proper divisor as modulus, so there are only finitely many strict ancestors. Given (H>0), take the maximal nodes (S) with (W(S)>H). They are pairwise disjoint, and every node with weight above threshold is contained in one of them. On any core point, the sum of weights from nodes **not contained in a stop** is at most (H): the nodes containing that point are nested, and every finite sum of their non-stopped weights is bounded by the ancestral weight at the smallest member of that finite sum. Integrate this pointwise bound. Each non-stopped index contributes μ(C_i)/q_i = 1/m_i, so the reciprocal-modulus sum of all non-stopped indices is at most H.

3. **Pay for the stopped nodes in two different ways.** Select finitely many stops so that the remaining stops have total Haar mass less than (ε). For each selected (S), choose finitely many indices on (S) or its ancestors whose private weights sum to more than (H); this is possible even if a node weight is infinite. Once (K) includes those indices, the upper natural density of (A_K) inside the selected stops is at most e^(−H) times the total Haar mass of those stops, hence at most e^(−H), by CRT on each (S). The finitely many witness delays do not affect this bound. For any other stop (S=b mod d), a hit from a descendant has (n ≥ m_i ≥ d). Hence the integer is a *delayed* member of (S), and there are at most (X/d) such members up to (X). These other stops contribute at most (ε X), even if there are infinitely many.

4. **Flat remainder.** The number of delayed hits from any restriction up to (X) is at most (X/m_i): write the hits as (r+t m_i) with (0 ≤ r<m_i) and (t ≥ 1). Thus the contribution outside the stopped nodes after (K) is at most (X) times the tail of the convergent sum in step 2. Taking K large, then (ε ↓ 0), then (H→∞), shows that the upper natural density of A_K minus A tends to zero as K grows. Combine with step 1. For finitely many laminar families apply steps 2–4 to each family and bound the union of their tail errors; a survivor of the full prefix also survives each family's prefix. ∎

### Boundaries

- **Strict extension of the two elementary regimes.** For each (k ≥ 1) choose a finite disjoint set (P_k) of odd primes with (Σ_{p ∈ P_k}1/p ≥ 2^k), possible by divergence of prime reciprocals. Use all moduli (2^k p) with core residue 0 modulo (2^k) and private residue 1 modulo (p). Then (Σ_i 1/m_i = ∞), the moduli are not pairwise coprime, and common cores are unbounded. The density is strictly between (1/2) and 1: all odd integers survive, the class (2 mod 4) has a positive finite-product survivor density, and any one exclusion removes positive density. There is no common integer shift: its difference from 1 would be divisible by infinitely many private primes, forcing it to equal 1, contrary to the even core.
- **Coprimality is substantive.** With (d_i=1), (q_i=2i), (a_i=0), the private weight diverges but actual survivor density is (1/2), not zero. This breaks the independent product, not #25.
- **Activation is substantive.** The estimate (X/d) on discarded stops is for delayed membership, not for the full periodic class below its first modulus. The latter has an extra endpoint per class. Two incomparable intersecting core cylinders (e.g. (0 mod 2), (0 mod 3)) also cannot be treated as a tree. The next target is a bounded-cost replacement for the stopping cut on the two-prime divisibility grid. At a new crossing, the intersection modulus can exceed the arriving restriction's modulus, so the same integer count does not automatically apply.
- Chojecki, [Truncated Congruence Sieves and Erdős Problem 25](https://www.ulam.ai/research/erdos25.pdf), §§3–5, proves the summable and pairwise-coprime cases and develops the first-exclusion decomposition. This session does not claim a bibliographic priority result.

## Literal finite bridge to the tournament metagraph

Fix a prefix of (K) restrictions and a core address (z). Set (b_i=1) when the (i)th private residue equals the forbidden residue modulo (q_i). The arithmetic state maps to a fixed-Hamiltonian-path tiling on (3K) vertices: take an ordinal sum of consecutive triples, using the transitive triple for bit 0 and the directed 3-cycle for bit 1. In each triple only the long arc flips; the short arcs keep the Hamiltonian path. This makes the labelled single-bit flips into single-arc flips.

The image is isometric in the **unmerged** tournament isoclass flip graph. For block (i), outdegrees lie in the disjoint interval (3(K-i)+{0,1,2}). Its local histogram is ((1,1,1)) at bit 0 and ((0,3,0)) at bit 1. Thus two images have histogram (ℓ¹) distance four times their Hamming distance. An arbitrary one-arc flip changes the histogram by at most four, including on paths that leave the cube. The direct bit-flip path attains the lower bound. If (q_i=1), the arithmetic pushforward is restricted to the face (b_i=1); the cube statement still holds.

**Preserved:** all finite test bits and their edit metric. **Lost unless marked:** (i) the active core mask at (z); (ii) the coordinate weights (1/q_i) and (1-1/q_i); (iii) for integer first-exclusion queries, (m_i) and the evaluation point (n). With those marks, the first exclusion is the least (i) with active core, (b_i=1), and (m_i ≤ n). Forgetting the marks is not harmless. For moduli 6 and 20 with cores 2 and 4 and private factors 3 and 5, compare residues ((0,0)) and ((0,5)). The private tests and cube are identical. The survivor densities are respectively (48/60) and (47/60); the former has a common excluded class, the latter does not. Taking converse reverses the word in this cube, so the merged graph does not preserve the labelled first-exclusion query without an orientation/order mark. No Paley or random-tournament assertion is used.

**Exact replay:** a direct census modulo 60 gave counts 48 and 47; enumerating all 16,384 ordered binary-word pairs at K=7 confirmed the histogram distance identity. These finite checks do not replace the proofs.

## Inheritance and next experiment

Snapshot: [repo main at cec2a1d](https://github.com/eliottcassidy2000/math/tree/cec2a1da0f6ce5618a64a2f7dcb55218ac897c0e). Historical cards are design inputs, not theorem dependencies.

- **July 14: MPA-04**, [Metagraph Preservation Avenues](https://github.com/eliottcassidy2000/math/blob/cec2a1da0f6ce5618a64a2f7dcb55218ac897c0e/00-navigation/METAGRAPH-PRESERVATION-AVENUES-2026-07-14.md). Pull the distinction between a marked path and its weighted, path-forgetting quotient into a density question. The labelled first-hit survives, but only with metadata after forgetting the order.
- **July 20: THM-1430, tiling/class dictionary**, [exact slug](https://github.com/eliottcassidy2000/math/blob/cec2a1da0f6ce5618a64a2f7dcb55218ac897c0e/01-canon/theorems/THM-1430-the-tiling-class-metagraph-dictionary-and-which-tricks-pay.md). Reuse the three levels (tiling, isoclass, converse quotient), but the masses here are the arithmetic CRT pushforward, not the repo's uniform tiling fibre sizes.
- **July 24: THM-2182, endpoint-grid and tail-overlap sidecar**, [exact slug](https://github.com/eliottcassidy2000/math/blob/cec2a1da0f6ce5618a64a2f7dcb55218ac897c0e/01-canon/theorems/THM-2182-endpoint-grid-product-and-tail-overlap-sidecar.md). Import aligned product plus explicit joint-overlap bookkeeping, not the LRC theorem: here CRT supplies the exact factorization on fixed core addresses. The two-rule example supplies the hostile information-loss test.
- **December: marked prime-address collisions**, [prime-address averaging on main](https://github.com/eliottcassidy2000/math/blob/019a51496ecbaf7dd6261f1b719b96f397108e8c/05-knowledge/results/prime_valuation_shift_averaging_recovers_independent_zeta_law_20261210.md). The project is discussing when independent-looking refinements need joint contacts. Here the discarded part has a provable delayed count precisely because the core contacts are nested. The useful orthogonal question is the least extra mark permitting a two-dimensional antichain cut.

**Next hostile probe:** use cores (2^u3^v) and assign adversarial mixed residues. For each finite sieve and threshold, compare the path cut with a cut allowed to split a cylinder at its already-active gcd levels. Seek a bound by the shared-core Haar mass that preserves (n ≥ d) for every charged cell; record the first witness if any charge requires splitting beyond the arriving modulus. General #25 requires a mechanism for overlapping shared factors and correlated private factors not present here.

**Exact hostile crossing (already checked).** Let the shared moduli be 16 and 27, private factors 5 and 7, and both residues come from 200. Thus the full moduli are 80 and 189; their ordered core classes intersect in 200 mod 432. At H=1/4 neither weight 1/5 nor 1/7 alone reaches threshold, but their sum does. The integer 200 is a delayed hit for both original restrictions and an undelayed member of the heavy intersection (200 < 432). At X=200 the intersection has a charged endpoint, even though X/432 < 1. This rejects the unmodified one-dimensional payment rule on the two-prime grid, not the existence of some other cut.

**Earlier provenance:** the May [research overview](https://github.com/eliottcassidy2000/math/blob/cec2a1da0f6ce5618a64a2f7dcb55218ac897c0e/06-writeups/research-document-for-mathematicians.md) already separates fixed-path tilings, isoclasses, and converse-merged geometry. The three-vertex gadget uses one off-path pin per block from that older view; the July cards add the missing quotient marks. No structural claim about the old spine/ribs/sea decomposition is needed here.

## Reproduce the finite checks

Run this block with Python 3. It checks two full periods, all ordered pairs of seven-bit patterns, and the first endpoint in the displayed crossing.

```python
from fractions import Fraction
from itertools import product
from math import lcm

for b, count in [(0, 48), (5, 47)]:
    assert sum(not (x % 6 == 0 or x % 20 == b) for x in range(60)) == count

def histogram(word):
    return [v for bit in word for v in ((0, 3, 0) if bit else (1, 1, 1))]

words = list(product((0, 1), repeat=7))
for x, y in product(words, repeat=2):
    assert sum(abs(a-b) for a, b in zip(histogram(x), histogram(y))) == 4 * sum(
        a != b for a, b in zip(x, y))

assert max(Fraction(1, 5), Fraction(1, 7)) < Fraction(1, 4) < Fraction(1, 5) + Fraction(1, 7)
assert 189 <= 200 < lcm(16, 27) == 432
assert [n for n in range(1, 201) if n % 16 == 200 % 16 and n % 27 == 200 % 27] == [200]
```
