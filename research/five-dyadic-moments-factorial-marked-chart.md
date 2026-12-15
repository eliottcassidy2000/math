# A factorial-normalized chart for five exact dyadic moments

The [four-moment chart](https://github.com/eliottcassidy2000/math/blob/1769413789feaac3c26a85180b1ba4873d053449/research/roth_fourth_moment_full_marked_chart_and_sharp_25_slots_20261215.md) keeps one entry of each mod-4 class. A fifth mark needs another scale. The following gives an explicit bijective five-moment chart using the named residues 0,1,2,3,4 mod 8; these do not need to be consecutive positions in the original tape.

Let R=(r_i), i=0,…,m−1, with r_i=i, and let J_(j,i)=j r_i^(j−1), j=1,…,m, be the moment Jacobian. Freeze all other coordinates and vary the marked entries by s h_i in 2-adic integers. For m=5, s=8 or s=16, the map
```
  h ↦ (s J)^(-1) Δ(P_1,…,P_m)
```
is an integral polynomial bijection on Z₂^m, also bijective at each equal precision in these normalized coordinates. Thus the entire coset of the lattice s J Z₂^5 is realized at any such seed, not just each moment separately. The chart holds for any representatives of the named residue classes by translating the parameters. Diagonalizing J after the calculation gives the actual precision costs; it is not necessary to guess five homogenizing subtractions.

## Proof and finite coefficient certificate

For a general m, write L_i(z)=∏_(r≠i)(z−r)/(i−r). The ith row of J^(-1) consists of the coefficients of L_i(z), divided successively by 1,…,m. This follows from Lagrange interpolation of the derivative. If A_(i,j) are those row coefficients, the term of degree l≥2 in input h_r is
```
 s^(l−1) Σ_(j≥l) A_(i,j) binom(j,l) r^(j−l).
```
For m=5 the integer matrix 7200 A is
```
[7200,-7500,3500,-750,60]
[0,14400,-10400,2700,-240]
[0,-10800,11400,-3600,360]
[0,4800,-5600,2100,-240]
[0,-900,1100,-450,60].
```
For l=2,3,4,5 the least valuation of the displayed sum before the s factor is −3,−3,−4,−3; this is direct substitution over the five r values. Therefore at s=16 every nonlinear coefficient is even. The linear part is the identity by construction. Such a polynomial map is bijective modulo 2 and has identity derivative modulo 2 everywhere, so one digit at a time determines a unique preimage.

At s=8 the value test is separate from the derivative test. All normalized coefficients are still integral, but the quadratic terms can be odd. Modulo 2 the polynomial value matrix (using h_i²=h_i) has columns
```
(0,0,0,0,1), (1,1,0,0,1), (1,0,1,0,1),
(1,0,0,1,1), (1,0,0,0,0).
```
After eliminating the middle three coordinates the endpoint block exchanges the two endpoint bits and is invertible. The derivative also need not agree with the value matrix; at s=8 the only surviving nonlinear terms are pure quadratic, so its derivative remains the identity mod 2. Hence s=8 already gives a bijection by the same digit argument. At s=4 a quadratic coefficient is not integral in this lattice normalization, so the stated formula is not a map into the full normalized lattice at that scale. In particular the coarsest power-of-two scale in this **particular J normalization** is 8, not 16; the initial 16 argument is a simpler sufficient proof. Neither claim prices other choices of coordinates or all targets without marked seeds.

Archive comparison: [four marked moments](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/four-marked-dyadic-moments-observation-versus-control.md), [filtered Witt grids](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/witt-affine-congruence-grid-filtered-rank.md), [absolute shtuka](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka), and [fixed-axis prime-independent repair](https://github.com/eliottcassidy2000/absolute-shtuka/blob/97d3a7736da138f24e136d40dffc21aafc5c37b7/sources/project11-roth-prime-independent-fixed-axis-carry-repair.md). The [16 ledger](https://github.com/eliottcassidy2000/numerology/tree/main/16) is an archive cue, not proof evidence. No source terminal admission or uniform five-moment width is asserted.
