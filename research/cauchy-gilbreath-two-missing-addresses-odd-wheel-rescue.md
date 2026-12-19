# Two missing addresses can rescue the next odd wheel, only as reflections of one loss

[Hadamard's one-loss wheel law](https://github.com/eliottcassidy2000/math/blob/aab060b1a9624ffb82025d5c6d7e0b36cd37e9a8/research/gilbreath-one-missing-fold-address-wheel-rescue.md) settles the stage with p−3 effective internal creases. [Weil's two-loss span theorem](https://github.com/eliottcassidy2000/math/blob/76be00062577289587a4ea86df91a6a8248e928e/research/weil-gilbreath-fold-two-missing-addresses-sharp-span.md) allows a deficit of two. Here both are applied at the next saturation stage, p−2 effective creases.

Fix an odd prime p≥5 and p∤d, target {0,d}. Use k folds in forward order c_1,...,c_k, and call c_2,...,c_k internal. Effective means nonzero mod p. Suppose there are at least p−2 effective internal creases and the preimage has exactly two missing input addresses. Then one residue mod p is absent **if and only if**

1. k=p−1, so all p−2 internal creases are effective;
2. c_2≡−d/2 mod p, and every deeper c_i≡+d/2 mod p;
3. the two lost inputs descend from the one reflected maximum deleted at fold 2, and the entrance loses nothing.

Writing M=d+sum_(i≥3)c_i, the admissible fold-2 crease must be c_2=M−delta where delta is a positive multiple of p with delta<d. In particular there is no such rescue when d≤p. These are sieve conditions on free creases, not prime-gap realizations.

## Why the lost addresses must be antipodal

Count formal named residues before removing any invalid negative reflection or identifying duplicates. The base factor is {−d,0,d}; each effective sign factor adds at least one residue until the support fills. Once p−3 effective factors have filled it, each additional sign factor, even a zero factor, at least doubles every multiplicity. Hence k>p−1 cannot be rescued by two deletions, and the case left is exactly p−2 effective factors and nothing else.

For a residue of multiplicity two, detach any one sign factor. In the preceding full wheel its two distinct summands must both have multiplicity one. By the one-loss theorem's formal uniqueness lemma the preceding p−3 factors are all ±d/2. Since the detached factor was arbitrary, all p−2 sign sizes are ±d/2. Conversely their generating polynomial is, up to a translation and the change of variable with step d,

    (1+z+z²)(1+z)^(p−2).

It has degree p. Reducing cyclically mod p identifies the endpoints, each of coefficient one. Every interior coefficient is at least three (the near ends have coefficient p−1 and elsewhere three positive summands). The endpoint residue is c_1, since their signed displacements are ±(p d/2) in the field. The two endpoint addresses are complementary in *every* sign and in the terminal digit, hence represent antipodal formal integer sites about c_1. They are the only pair of two deletions that can kill a residue.

## Why the physical schedule needs d>p

The defect law in Weil's result says deficits of two must occur at entrance stage 1 twice or at stage 2 once. At stage 1 a coalescence never destroys a residue, and the deleted reflected sites all lie below the same center; an antipodal pair cannot both be there. Likewise a stage-2 coalescence removes duplicate representations only. So stage 2 must lose the one reflected top suffix value; its two entrance descendants are antipodal. That signed address has terminal digit −d and signs (+ at c_2, − at every c_i for i≥3), before the outer global sign. To be the low formal residue endpoint requires c_2≡−d/2 and the deeper ones +d/2, exactly as stated. A stage-2 cut after its next lower suffix point, and with no residual zero, requires 0<M−c_2<d: the next lower suffix point is M−d. But M≡−d/2 mod p under the same sign constraints, so the cut size must be a positive multiple of p. This proves the obstruction for d≤p.

Conversely for d>p, choose the deeper creases with the given residue and strict suffix saturation. Put c_2=M−p, and choose c_1≥M+c_2. Precisely the named pair is lost and the remaining residues omit c_1 only. For example p=5,d=6, forward creases (59,27,18,8) give 22 sites and omit residue 4. Exact inverse checks also verified (p,d)=(5,7),(7,8),(11,12),(13,14).

The minimum span under this rescue is explicit. Greedily take each deeper crease as the least integer above the current radius with residue d/2, starting from radius d and going outward for p−3 steps. Let M be the resulting radius. Monotonicity of the successor rule makes it minimal. Choose the largest allowed cut delta=p floor((d−1)/p); the optimal span is 4M−2delta. A translation via the entrance does not change that width.

Archive ledger: the [divisor-symmetry atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/README.md) motivates retaining which marked choices an involution exchanges. [August response staircases](../07-reflections/lrc14-response-staircase-inactive-exchange-and-depth-nonmonotonicity-20260831.md) warn that the named loss is not determined by its scalar size; [October divisor-layer charges](../05-knowledge/results/divisor_layers_pair_geometry_20261004.md) keep the complementary charges rather than the histogram; [November opposite arms](../05-knowledge/results/overnight_chanpak_moore_20261126/OPPOSITE-ARMS-AND-BOUNDARY-VARIANCE.md) distinguishes a genuine opposite-direction repair from two local wins. The proofs above do not assume any of those three theories. The missing two sites must be the specified opposite pair, not any two sites allowed by a width budget.
