# Exact hidden-XOR width budgets for four through eight names

Extend the [four-name tradeoff](https://github.com/eliottcassidy2000/absolute-shtuka/blob/15aba4cd380de1324edbf5bef189cdd0401e9dad/sources/witt-four-name-overlap-exact-width-distance-budget.md) and the [general last anchored XOR register](https://github.com/eliottcassidy2000/abstract-structures/blob/72a2681f3a544c6c1e65a7394d1438b46f055edf/abstract-concepts/witt-cube-orbit-last-overlap-sharp-width.md). Let K be the number of named words, translate one to zero, and retain the weights of all **proper** XORs of the K−1 remaining names. Assume same parity and pair separation at least 2s. Write B=2^(K−2), q=B/4, and
```
K                4     5,6     7,8
λ_K              3     10/3    7/2
```
A hidden gap of Bj in the missing anchored weight is possible in width n if and only if
```
n ≥ Bj + ceil(λ_K max(s−qj,0)),       j≥0.
```
In particular the largest gap at each feasible n is
```
B min(floor(n/B), floor((n−λ_K s)/(B−λ_K q))).
```
Configurations are feasible iff n≥ceil(λ_K s). For five names this becomes 8 min(floor(n/8),floor((3n−10s)/4)); for six names the outer factor is 16 and the second denominator becomes 8. The missing weight is *anchored*: when K is odd the raw XOR of all unanchored words is not translation invariant.

## Only the shared columns have to pay the remaining separation

The top Walsh character forces opposite parity banks as soon as every lower anchored XOR is fixed. For a difference of j in bank multiplicity, each side must contain j wholly disjoint copies of its bank; the remaining columns are common. One bank contributes B/2 to each pair distance (including pairs with the anchor), because a one-name or two-name linear functional is independent of the top character. The common columns must supply residual even separation 2 max(s−qj,0). Conversely append any optimal common residual configuration, after anchoring it, to both opposite banks. Its lower Walsh coefficients agree by construction, and it cannot change the missing gap. Zero-padding gives every larger width.

## Exact residual codes, not only a sum bound

For K binary words at even separation 2u, a column can separate at most floor(K²/4) unordered pairs. Summing all distances gives length at least ceil(λ_K u), where λ_K=K(K−1)/floor(K²/4). For K=4 through 8 the bound is always attained:

- K=4: repeat the three-coordinate binary simplex, which gains separation two per three columns.
- K=5,6: the ten unordered balanced cuts of **six** labels are a ten-column block with every pair separated six times. Restrict the same block to five labels if needed. This handles u modulo 3. For the remainder one, use five or six words of the four-coordinate even-parity code, gaining separation two in four columns. For remainder two, use five or six words of the seven-coordinate simplex, gaining separation four in seven columns.
- K=7,8: use the seven-coordinate binary simplex for each two units of u; use the length-four even-payoff code for the odd remainder. The length-four code has eight words at minimum distance two.

The binary simplex on eight words is the table whose row labelled x∈F₂³ and column labelled a≠0 has entry x·a. Any two rows differ at exactly four of the seven columns. The length-four even-parity code and simplex are used only as residual blocks; the argument does not say every optimal residual code has this form.

If the same-parity requirement is dropped and one asks for odd minimum distance 2s−1, the exact required width for each j is one less precisely when s−qj>0. In fact the common residual code of positive odd minimum distance is exactly one coordinate shorter than the corresponding even case: append parity for the lower bound, or puncture one coordinate for the upper bound. Once the bank already pays the entire separation, no common coordinate can be subtracted.

## What transfers and what does not

- [March Hadamard simplex and half-volume structure](https://github.com/eliottcassidy2000/math/commit/a8a02087f7feaac2ae87d22043309eef3ed8c46b): the simplex supplies uniform pair distances without adding a hidden tagged pair.
- [July balanced-cut orientation](https://github.com/eliottcassidy2000/math/commit/59b85d27153660d7a0873f7a2997ee79adf910d7): the sum bound is sharp only after the individual cut incidences are packed, rather than merely averaged.
- [November exact-marginal phase probes](https://github.com/eliottcassidy2000/math/commit/5a943c3e015675f4c65f53f4e2bc9cbb1bd32a5d): preserve every lower marginal and isolate the last hidden coordinate before pricing it.

For more names the parity-bank reduction remains exact in terms of the minimum binary code length for the residual separation; we have not evaluated that separate length problem in general. These are labelled cube isometries, not tournament vertex relabellings or arithmetic gluing.
