# Exact first-two rational quotient count on the full-rank arithmetic star

Follow the [12/2/0 invariant-Lagrangian classification](https://github.com/eliottcassidy2000/math/blob/a13f7e4e615f281129844ef27f62d72522c502ba/research/gauss-erdos-star-arithmetic-mod4-invariant-lagrangian-exact-twist-count.md), [Weil's top-socle identification](https://github.com/eliottcassidy2000/math/blob/6da090f00494140521caeb241b74980d34c7ab39/research/weil-kummer-genus17-generic-monodromy-top-socle-and-second-quotient-lines.md) and [his full four-stage flag transition](https://github.com/eliottcassidy2000/math/blob/5de2f135aec3c110be35df54277a336fb1e2ae54/research/weil-erdos-star-all-four-polarized-dyadic-quotient-chains.md). Use Heraclitus's arithmetic normalization and generic six independent untwisted classes, or a specialization retaining all six.

**Theorem.** Among the 12 first Lagrangians with entirely rational second 2-torsion, precisely nine have a=dim(H∩4K)=5 and three have a=6. Therefore the exact number of admissible rational first-two-stage chains with this full-rational-second-torsion restriction is
```
9 Lag(13)+3 Lag(14) = 290183114579731830762303408052500,
Lag(j)=product_{i=1}^j(2^i+1).
```
For a pure independent twist bank with exactly two of the three phase characters equal, the two surviving first Lagrangians have a=5,6 once each, giving Lag(13)+Lag(14) chains. All-equal restores the full count, all-distinct gives zero in this restricted family. Other first quotients can still admit rational individual second subgroups despite not having all second torsion rational; this is not a count of ALL rational partial chains, nor a third-stage rationality assertion.

## Integral flag intersection, not just a mod-4 invariant subspace

In each monic odd character model label branch classes P_i relative to the chosen infinity. The top socle S=4K is spanned by the simultaneous pair classes P_i+P_j over all blocks in which the two named finite labels occur. For an original quartic the last finite branch is moved to infinity (its P is zero), and the final remaining cubic root class equals the XOR of the two displayed basis vectors. In the degree-five factor the final finite root likewise equals XOR of the four basis vectors. Thus all ten simultaneous pair vectors are computed in exactly the same bases as the six displacement matrices. Their rank is nine, in agreement with Weil's integral identification.

The twelve Lagrangians from the previous proof have a convenient two-label code:
1. In the simple fourfold isotype, take one of the three pairings of the four planes (9,1),(10,1),(12,1),(15,1 first plane), maintaining the intertwiners. Its matching determines the two diagonal pairs.
2. In the six-plane triangular isotype, take z=000 or one of the three even weight-two lines z=011,101,110 on the three masks 11,13,14. The vertical complement is the exact orthogonal annihilator, not an arbitrary graph.
All other components are unique.

The direct rank table is
|fourfold matching, indexing planes 0,1,2,3|z=000|011|101|110|
|---|---:|---:|---:|---:|
|01 / 23|5|5|5|6|
|02 / 13|5|5|6|5|
|03 / 12|5|6|5|5|

Each entry is rank(H)+rank(S)-rank(H+S) in the actual named branch-class bases. All 12 have rank17, and the six generator invariance/pairing tests passed 24,276 direct binary checks. For exactly two equal independent twists, the matching is the two equal-weight pairs and the surviving nonzero z is precisely its marked counterpart at the a=6 entry. This follows from the explicit twist mask equalities.

After quotient by H, Weil's flag theorem for the original multiplier-16 character isogeny gives residual multiplier-eight kernel type (2)^(8+a)(4)^(8+a)(8)^(9-a). Thus its socle radical has dimension 9-a; the symplectic quotient dimension is 2(8+a). There are exactly Lag(8+a) admissible second Lagrangian subgroups. Each is defined over the field because the entire second 2-torsion is rational by construction of H. All these factor the retained kernel, so the exact count is as displayed.

## Three archive lenses
- [Active-character rank by linear union/intersection recursion](https://github.com/eliottcassidy2000/math/commit/f1bcc5d176c3b995d4b1691fd24edc93c9b9234c): use actual rank(H+S), not independent dimensions of the two marked subspaces.
- [Fano surface trichotomy and marked Richelot bridges](https://github.com/eliottcassidy2000/math/commit/c24c123d86fd56ffefac22420f64cb61763d3224): changing which pair is marked changes the quotient type.
- [Petersen pentagon operator and signed carry cocycle](https://github.com/eliottcassidy2000/math/commit/f17bc9393834e36f1aeca69f75759e4981bdcd57): the co-polar matching retains which partner is linked, analogous to the marked a=6 entries rather than numerical equality of counts.

Exact finite binary calculation and polarized-kernel deduction; no Galois claim for higher torsion, dependent-on-base twists, or global conjectures.
