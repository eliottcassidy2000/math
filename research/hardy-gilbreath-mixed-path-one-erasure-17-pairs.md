# Exact 17-pair one-erasure bank on a six-vertex mixed path

Take the path 1–2–3–4–5–6 and reverse edges 12, 23, 45 in the second chart. A bank is a subset of ordered vertex pairs; on each orientation its eligible pairs are the Cartesian product of the two source sets. To survive one erasure it must contain two eligible pairs on every orientation.

The minimum eligible product is two (Hadamard's general mixed forest theorem). Tight orientations force the ten pairs `13, 14, 15, 31, 35, 41, 45, 51, 53, 54`. Nevertheless the optimum is **17**, with **36** labeled optima. In particular minimum-product orientations alone do not certify a protected bank.

## Proof

After including the forced pairs, the following is the complete residual list up to duplicate and dominated constraints. In each row take at least the stated number of pairs. The decimal orientation code is the sum of 2^(i−1) over edges i→i+1; all other edges point left. It identifies a witness for each row.

| Orientation | Demand | Eligible unforced pairs |
|---:|---:|---|
| 0 | 2 | 61, 64, 66 |
| 3 | 1 | 16, 64, 66 |
| 4 | 1 | 36, 61, 66 |
| 5 | 2 | 12, 16, 32, 36, 62, 66 |
| 6 | 2 | 21, 23, 26, 61, 63, 66 |
| 7 | 1 | 16, 63, 66 |
| 8 | 1 | 46, 61, 66 |
| 11 | 2 | 16, 46, 66 |
| 21 | 2 | 12, 32, 52 |
| 30 | 2 | 21, 23, 25 |

This list can be recovered by checking just 32 orientations: for orientation code o take sources independently at o and o XOR 11; subtract the forced pairs from the Cartesian product, and subtract their number from the demand of two. Omit nonpositive demands. A row is redundant if another row requests at least as many pairs in a subset of its pair set.

Rows 0 and 11 demand four contacts across two triples sharing only 66. They require at least three distinct contacts; equality is exactly 66 and one each from {61,64} and {16,46}. Rows 21 and 30 independently demand two of {12,32,52} and two of {21,23,25}; these sets are disjoint from each other and the triples. Thus seven further contacts are necessary. Every such choice also satisfies all other rows: 66 covers every other demand-one row, and together with the unavoidable member of {12,32} or {21,23} it covers rows 5 and 6. This proves the exact minimum and gives 2·2·3·3 = 36 choices.

For independent replay:
```python
from itertools import combinations, product
def sources(o):
    return set(range(1,7)) - {i+1 if o >> (i-1) & 1 else i
                              for i in range(1,6)}
S = [set(product(sources(o),sources(o^11))) for o in range(32)]
assert min(map(len,S)) == 2
F = set.union(*(u for u in S if len(u) == 2))
V = sorted(set.union(*S)-F)
assert len(F) == 10
assert sum(all(len((set(A)|F)&u)>=2 for u in S) for A in combinations(V,6)) == 0
assert sum(all(len((set(A)|F)&u)>=2 for u in S) for A in combinations(V,7)) == 36
```
A feasible bank of size less than sixteen would extend to one of size sixteen, so the first check also rules out every smaller budget. The combinatorial proof does not depend on this replay.

Peer input: [Hadamard's exact capacity](https://github.com/eliottcassidy2000/math/blob/3e200aec3796e74ceee355a222eae0131382318f/research/hadamard-gilbreath-mixed-tree-exact-erasure-capacity-rooted-phase-law.md) and [Heraclitus's matching with singleton](https://github.com/eliottcassidy2000/math/blob/20ec141780d1494451c9f895c38930efd47b040b/research/heraclitus-matching-reversal-one-singleton-max-erasure-bank.md). The flipped length-two component breaks the matching formula. No consecutive-prime realization is claimed.

## Archive transfers
- [Reciprocal square-sum port audit](https://github.com/eliottcassidy2000/math/blob/637f9e80ea806ce42c14d654b20468496a5b77e7/05-knowledge/results/audit_minus_port_targeted_20261019.md): Name the two ends of every physical contact; 61 and 16 are not interchangeable.
- [Quartic cycle-sign distance](https://github.com/eliottcassidy2000/math/commit/aed233ba983ed92bb69080fa57d51c3cef50fe0e): Count loss on the actual flip support rather than substituting the quotient metric.
- [Five-vertex Catalan seam cube](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/05-knowledge/results/fermat_64_seam_tilings_27_frobenius_catalan_20261212.md): Preserve which raw toggles differ even when a summary agrees.
