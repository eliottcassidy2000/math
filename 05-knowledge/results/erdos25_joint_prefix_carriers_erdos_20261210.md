# Erdős #25: joint-prefix cuts with two individually dense axes

2026-12-10. **Status:** proved sufficient condition for a restricted case of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). Not a resolution or a Lean proof.

Use the delayed rules with m_i=d_i q_i, and assume the private cofactors q_i are pairwise coprime and coprime to every d_j. Assume all d_i are supported on a fixed finite prime set P. For distinct p,r in P and H≥1, let J_{p,r}(H) be the set of distinct pairs (a_i mod p^H,a_i mod r^H) among rules with v_p(d_i),v_r(d_i)≥H. Put θ_{p,r}(H)=|J_{p,r}(H)|/(p^H r^H).

**Theorem.** If θ_{p,r}(H) tends to zero for every pair, the delayed survivor sieve is approximable by its finite prefixes and has ordinary density. The same conclusion holds if the sum of these costs tends to zero along one sequence of cut depths. Its value is the conditional CRT product from the [first checkpoint](erdos25_laminar_core_erdos_20261210.md); all [finite marked shift laws](erdos25_marked_shift_patterns_erdos_20261210.md) also apply.

**Proof.** At depth H, remove all rules with at least two deep coordinates. For each pair p,r, combine each pair label at depth H by CRT into a carrier modulo p^H r^H. That period divides every core charged to it, so all charged hits are delayed members of the carrier. All removed rules are covered at total cost at most Σ_{p<r}θ_{p,r}(H), even if a rule has many possible carriers. The [carrier lemma](erdos25_coordinate_carrier_cut_erdos_20261210.md) permits this cost to be taken arbitrarily small.

For the residual rules, split according to the unique deep prime (or none) and fix all other coordinates, including their exponents and residues. Only finitely many such types remain. In each type the fixed other coordinates are unchanged and the single variable prime runs over a chain of moduli. The marked core classes within that type are nested or disjoint. Each type, hence their finite union, is approximable by the earlier laminar proof. Apply the carrier lemma. QED.

**A class missed by either marginal test.** For every core 2^u3^v with u,v≥1, allow each residue whose lower min(u,v) binary digits are the parities of the corresponding ternary digits. Use this class catalogue as the core rules, choosing pairwise distinct private primes >3 and any private residues by CRT. At any depth H, the joint projected graph has exactly 3^H pairs, so θ_{2,3}(H)=2^(−H). Both marginal label sets, projected from simultaneous depth ≥H, are full: all ternary words occur, and every binary word is the image of its same digits read as a ternary word. Neither axis can be removed by a vanishing univariate prefix cut. Also all zero-centered cores are present; those at u+v=s form a crossing antichain of size s−1. Thus no finite laminar cover suffices before the joint cut.

The construction can be nonsummable in 1/m_i: append infinitely many rules with the fixed core 0 mod 6 and distinct private primes with divergent reciprocal sum, using a disjoint sparse infinite prime set with finite reciprocal sum for the original catalogue. This changes only an exponent-1 label already in the catalogue. The theorem is about the projected *joint* support, not the total reciprocal mass of the sieve.

**Replay.** The class counts can be checked without enumerating the delayed rules:
```python
from itertools import product
for h in range(1, 8):
    words = list(product(range(3), repeat=h))
    labels = {(tuple(t%2 for t in word), word) for word in words}
    assert len(labels) == 3**h
    assert len({b for b,t in labels}) == 2**h
    assert len({t for b,t in labels}) == 3**h
```

**Inheritance and limit.** The [tight-population semilinear result](https://github.com/eliottcassidy2000/math/blob/13b77e77b6bfc6ebd409855d7c7b5a72b16b3bac/05-knowledge/results/tournament_bounded_deficit_marked_population_semilinear_families_20261210.md) motivated keeping a joint vector instead of separately projecting each coordinate. July's [THM-2182 overlap sidecar](https://github.com/eliottcassidy2000/math/blob/cec2a1da0f6ce5618a64a2f7dcb55218ac897c0e/01-canon/theorems/THM-2182-endpoint-grid-product-and-tail-overlap-sidecar.md) supplies the older joint-not-marginal design lens. The only proof dependencies here are delayed carrier counting and the laminar result. If two deep axes have positive joint tail mass, this argument no longer makes their total endpoint charge small; any further result needs to retain the private weights or earlier survivors inside those joint carriers.
