# Exact square-zero jet defect of diagonal multilinear maps

Cyclic 23/223 · 000211. Revisited [partition-rank / analytic-rank theorem](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000211-partition-rank-vs-analytic-rank/tex/taylor.tex), introductory peeling, Taylor expansion, bounded-degree solutions, family/halving and descent passages. This is a new result distinct from the earlier matrix-pencil generic-rank session: it measures the source's infinitesimal defect exactly at the singular origin in a diagonal family.

Take K=F_q, d≥2, and R=K[e_1,...,e_d]/(e_i²), maximal ideal m. Consider
F(x_1,...,x_d)=Σ_{j=1}^t x_{1j}...x_{dj},  x_i∈K^t.
At the origin the Jacobian has rank zero. In a random m-deformation each of the d factors has zero constant, so the only surviving coefficient of F is that of e_1...e_d. It is the sum of t independent permanents of d×d uniform matrices over K. Higher coefficients cannot contribute because multiplication requires d disjoint nonempty supports in d positions.

Let b_d(q) denote the probability that every (d−1)-row permanental cofactor vanishes in a uniform (d−1)×d matrix. Conditional on the first d−1 rows, the permanent is either identically zero in the last row or uniform over K. Thus each permanent has law b_d δ_0+(1−b_d)Unif(K). Its t-fold additive convolution has law b_d^t δ_0+(1−b_d^t)Unif(K). The Taylor defect from the source is exactly
```
−log_q [1/q+(1−1/q)b_d(q)^t].
```
This is a separate statistic from analytic rank of the original multilinear map, whose bias is 1/q+(1−1/q)[1−(1−1/q)^(d−1)]^t, by conditioning on the first d−1 of the scalar factors. In particular d=2 yields b=1/q² rather than original scalar coefficient 1/q.

**Characteristic two, all d.** Permanent equals determinant. All cofactors vanish exactly if the first d−1 rows are linearly dependent, so
b_d(q)=1−∏_{i=0}^{d−2}(1−q^(i−d)).
This works for every q of characteristic two.

**Odd q, d=3.** For first two rows a,b the cofactor constraints are a_i b_j+a_j b_i=0 for each i<j. If supp(a) has size 0, all q³ choices of b work; if size 1, b is confined to that one coordinate; if size 2, b is confined to those coordinates with one linear equation; if size 3, putting v_i=b_i/a_i yields v_i+v_j=0 all pairs, hence v_i=0 in odd characteristic. Counting a by its support gives
```
q⁶ b_3(q)=q³+3(q−1)q+3(q−1)²q+(q−1)³.
```
At q=3, the numerator is 89. This is an exact new appearance of 89 with no numerical significance asserted to the Golay count. At q=2 numerator 22 follows the determinant formula; at q=5,7,11 the odd numerators are 489,1441,5961.

Proof covers all prime powers in the stated characteristics. Verification: 1,905,628 first-two-row checks q=2,3,5,7,11 against the above formulas. No Lean build. The exact defect does not by itself refine the source's general rank bound, because the source chooses random zeros rather than this single singular origin.

## Three niche archive roots
- [Absolute golden 11/89 square frame trace jets](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/05-knowledge/results/absolute_golden_11_89_square_frame_trace_jets_20261209.md): the new 89 is a literal cofactor census of the ternary three-jet.
- [First Witt–Hensel wedge and infinitesimal Plücker covariance](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/01-canon/theorems/THM-3175-first-witt-hensel-wedge-and-infinitesimal-pluecker-covariance.md): square-zero coefficient modes reveal the determinant/permanent split by characteristic.
- [Hadamard's two-hyperforest K4 obstruction](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/research/hadamard-essential-cube-cover-two-hyperforest-k4-obstruction.md): the source's multilinear cube requires mutually disjoint variable slots, here forcing exactly the top permanental coefficient.

This complements Fermat's digit-twisted local polynomial banks: the count at an origin distinguishes odd from even before any global lift. Next question: explicit b_d(q) at odd q,d≥4, where cofactor dependencies no longer reduce to the three pair equations.
