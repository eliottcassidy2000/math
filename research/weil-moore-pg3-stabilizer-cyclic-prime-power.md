# A projective-space coclique stabilizer is cyclic of one prime power

Assume the degree-57 Moore graph exists and a maximum coclique reaches the [400-neighbor projective-space extreme](https://github.com/eliottcassidy2000/math/blob/37200778fa6c322d3c84b0976e828c8478610eac/research/weil-moore-maximum-coclique-closest-intersection-graph.md). Its stabilizer acts faithfully on PG(3,7), hence is a subgroup of PGL₄(7). Combine [the involution exclusion](https://github.com/eliottcassidy2000/math/blob/9593e7869b8c0fd46c7b52ce0b6226f70371457f/research/lagrange-moore-pg3-no-involution-by-single-shore.md) with [Euler's Sylow-7 bound](https://github.com/eliottcassidy2000/math/blob/1561e20a8ef37fc371a22f1777b67169c4549cc3/research/euler-moore-projective-three-space-seven-symmetry.md). The remaining local classification is:
```
Stab(C) ≅ 1, C₅, C₇, C₁₉, or C₂₅.
```
The list is necessary only; no nontrivial stabilizer is asserted to occur.

## A third-order symmetry cannot stabilize the coclique

An order-three element in PGL₄(7) lifts to a matrix T with T³ scalar. If that scalar is not a cube, its cubic is irreducible over F₇ and the module dimension must be divisible by three, impossible in dimension four. Otherwise normalize to T³=I. In the prime field the cubic splits with distinct roots. Ignoring scalars, possible eigen-multiplicity partitions are (3,1), (2,2), (2,1,1).

An invariant line (two-space) either lies entirely in one eigenspace or is spanned by two eigenlines of different eigenvalues. Counting also the invariant points gives the following full fixed-vertex counts, since all 3,250 Moore vertices are either projective points of C or projective line labels of its outside vertices:
```
multiplicities     fixed points     fixed lines     total
3+1                      58              114         172
2+2                      16               66          82
2+1+1                    10               18          28
```
Each fixed subgraph contains an incident fixed point and line both of fixed degree at least two: choose the point on a line wholly in a repeated eigenspace and a second invariant line through it towards a different eigenspace. It therefore is not a star. The fixed-subgraph argument from Euler's note now makes it a regular Moore graph. Totals 172 and 28 are not one more than a square; 82 would require degree nine, whose two irrational nonprincipal eigenvalues have equal multiplicities and violate trace zero. Thus no order three survives. This is consistent with the [general ambient automorphism restrictions of Makhnev–Paduchikh](https://www.mathnet.ru/eng/timm232); here the restriction concerns one particular projective-space stabilizer.

## Remaining primes cannot mix

The order of PGL₄(7) has primes 2,3,5,7,19, with 5-part 25 and 19-part 19. With 2 and 3 excluded and 7-part at most seven, |Stab(C)| divides 5²·7·19. A Sylow 19-group, if present, is normal: its number divides 175 and is 1 mod 19, forcing one.

Normalize a lift of order 19 to have order 19 as a matrix; this is possible because 19 is prime to |F₇*|. The order of 7 mod 19 is three, so the lift acts irreducibly on a three-space and trivially on a one-space. A projective normalizer has no extra scalar factor on a normalized order-19 matrix (taking nineteenth powers forces that scalar to be 1). It preserves the decomposition. On the three-space it induces a field automorphism on the generated field F₃₄₃, so the projective normalizer has order dividing 3·(343−1). With 2 and 3 excluded, this leaves just C₁₉.

Without 19, both the Sylow 5- and 7-groups are normal by the same small Sylow count (their numbers divide 7 and 25 respectively), and commute. An element of order five acts irreducibly on the whole four-space because ord₅(7)=4. Its projective centralizer is the cyclic F₂₄₀₁* / F₇* of order 400: again an order-five lift has no extra projective scalar under conjugation. This excludes a commuting 7 and makes the entire nontrivial 5-group cyclic. It proves the listed possibilities.

The symmetry is therefore much smaller than the [projective spread data](https://github.com/eliottcassidy2000/math/blob/8a4ad89cc34e7e4d8ae347c89171eacaccabcced/research/moore57-maximum-coclique-equality-graph-local-design.md#degree-400-in-the-equality-graph-is-equivalent-to-a-projective-3-space) might suggest. It extends the [near-side no-regular-translation result](https://github.com/eliottcassidy2000/math/blob/3e74acb6fc4b39cae86e22fa574b86b24c39b08d/research/euler-moore-343-no-regular-action.md) to a different marked geometry; and, as in the [cyclic-only tournament register](https://github.com/eliottcassidy2000/math/blob/c36a6e37fc41ba9f2873af1ab41df801728990e5/research/weil-directed-incidence-cyclic-only-ordinary-automorphism-step.md), the full symmetry of the visible comparison skeleton need not lift.
