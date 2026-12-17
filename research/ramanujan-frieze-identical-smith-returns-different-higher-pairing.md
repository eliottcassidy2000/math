# Identical Smith returns can hide different joint frieze completions

The [higher-pivot example](https://github.com/eliottcassidy2000/math/blob/c5e5fea75f2157abff6e546136b650e7ff783cdb/research/frieze-higher-pivot-independent-completions-and-hidden-pairing.md) has identical anchor Gram matrices but different one-port kernel sizes. Here even the **entire Smith return group**, not just its cardinality, can agree while the full edge-labeled completion counts differ. This isolates the restricted alternating pairing as a further invariant.

Work over R=Z/4 with J=J₂⊕J₂, grouping coordinates (1,2) and (3,4). Compare the fixed four-column frames
```
P = diag(2,2,0,0),       Q = diag(2,0,2,0).
```
Both have zero anchor Gram matrix, and both have the same Smith exponents (1,1,2,2), counting a zero diagonal as exponent 2. With all new anchor readings zero their kernel groups are
```
K_P = (2R)² ⊕ R²,       K_Q = (R × 2R)².
```
Each is isomorphic as an additive group to (Z/2)² × (Z/4)². In particular all individual translation order counts agree. But J on K_P takes unit values, whereas J on K_Q takes only even values. For two new vertices whose mutual bracket must vanish, the completion counts are **1,408** and **2,176**, respectively. The exact ordered bracket histograms for residues 0,1,2,3 are (1408,768,1152,768) and (2176,0,1920,0).

For K_P the first plane is isotropic and gives 16 free ordered choices; the full second plane gives 88 zero pairs. For K_Q write an element as (a,2b,c,2d). Divide its bracket by 2 and reduce to the perfect symplectic form on F₂⁴ with coordinates (a mod2,b,c mod2,d). Each reduced vector has four lifts, and the number of ordered perpendicular pairs in F₂⁴ is 16+15·8=136. Multiplying by 16 gives 2176. Direct enumeration of 4096 ordered pairs in each kernel gives the displayed histograms.

## One symplectic plane at arbitrary precision

For a full plane over Z/p^e, the number C(p,e,m) of m ordered columns with all mutual brackets zero is
```
p^(2m floor(e/2))
 + sum_(0≤d<e/2)
    p^(2dm) · p^(e−2d−1)(p+1)
       · (p^((e−2d)m) − p^((e−2d−1)m)).
```
The first term counts all columns divisible by p^ceil(e/2), when every bracket vanishes automatically. Otherwise let d be the minimum valuation of any coordinate. Divide by p^d and reduce to precision s=e−2d, retaining at least one primitive vector. All columns now lie on the unique free rank-one line of that vector (extend a primitive vector to a basis, then use its zero bracket against every other vector). There are p^(s−1)(p+1) such lines, and p^(sm)−p^((s−1)m) coefficient tuples with at least one unit; each lifts in p^(2dm) ways. For p=2,e=2,m=2 this recovers 88 independently.

For K_P at arbitrary m use 4^m C(2,2,m). For K_Q use 4^m times the number of m-tuples in F₂⁴ whose span is isotropic. In a perfect 2r-dimensional field space that count is
```
sum_(0≤j≤min(r,m)) I(r,j) · product_(0≤i<j) (p^m−p^i),
I(r,j) = product_(0≤i<j) (p^(2r−i)−p^i)/(p^j−p^i).
```
Indeed build an ordered isotropic basis, choosing the next vector in the preceding span's perpendicular outside that span, then divide by its number of bases; for a fixed span the m columns must generate it. These formulas vary with the restricted form, not just the group on which it is defined.

The [earlier Smith read](https://github.com/eliottcassidy2000/abstract-structures/blob/4d010b62610740388cc6af74d497edb4b16256f7/concepts/guarded-computation/frieze-nonunit-pivot-sl2-orbits-and-marked-return-group.md) separate sizes from composition, and the [original marked scalar chart](https://github.com/eliottcassidy2000/math/blob/c0aed3aa36dc8665ec9a41c632bdb5bf84ef5245/research/ramanujan-tournament-simplex-plucker-frieze-and-mc3-returns.md) counts additive return orbits. Neither can read a pairing between two independent column choices. In this higher chart the correct shared information is the bracket form as well as the translation group. This is a fixed-frame modular result, not an assertion about a positive Mondrian tiling or an absolute-shtuka descent.
