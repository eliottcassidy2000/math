# All 64 Petersen pentagon transversals: exact integral lattice and XOR consistency

Start with the [six mutually intersection-two pentagons](https://github.com/eliottcassidy2000/math/blob/347ac1e9ffbcff780c408925eda04d87334f29f6/research/petersen-pentagon-xor-platonic-dual.md) in the Petersen graph, one from each complement pair. Their six-by-ten incidence matrix B is the dual of the hemi-icosahedral triangulation. Independently switch k of the six rows to their complements; let ε_i=1 on kept rows and −1 on switched rows. Then the **full integral column lattice** of the new 6×10 incidence matrix is
```
{v ∈ Z⁶ : ε·v ∈ (3−k) Z}.
```
The convention for k=3 is ε·v=0. Thus the whole 64-sheet Boolean cube has layers:
- k=0 or 6: rank 6 and saturation index 3, the two coherent Platonic packets.
- k=1 or 5: rank 6 and index 2: changing one pentagon moves the true integral defect from ternary to binary.
- k=2 or 4: rank 6 and index 1: a saturated read.
- k=3: rank 5 and saturated: one actual signed direction is lost even over Q.

## Proof without a maximal-minor enumeration

Write B'=diag(ε) B+u 1ᵗ, where u_i=(1−ε_i)/2. Every column has signed sum ε·v=3−k. The original triangular columns are
```
356 245 126 134 146 234 125 135 236 456 .
```
For every pair of distinct labels i,j, two triangular columns differ by e_i−e_j. The following is a direct certificate, mapping the pair of differing labels to the common edge of the two faces:
```
12:34 13:26 14:25 15:46 16:35 23:15 24:16 25:36
26:45 34:56 35:24 36:14 45:13 46:23 56:12
```
Hence the differences after switching span the entire primitive lattice ε^⊥, since the constant added column cancels and the sign diagonal is unimodular. One column then supplies exactly the multiples of 3−k in the quotient Z⁶/ε^⊥. This gives the formula and the Smith claims. All 64 cases were also checked directly by maximal-minor gcds, using five-minors for the rank-five layer.

## Which phase entered the Gram read?

For i≠j the new pair intersection is 2 if ε_i=ε_j and 3 otherwise. The full intersection discrepancy is therefore the cut of the switched labels in K₆, with exactly k(6−k) changed pair reads. All pair checks pass iff k=0 or 6; they are the two choices of sheets over the same six complement labels. Mod 2 the individual pair checks are precisely XORs of the choice bits, up to the baseline. The full Gram is
```
3I + (5·11ᵗ − εεᵗ)/2.
```
In characteristic five it always has rank five and loses the ε direction. At k=3 that direction is already lost by the direct reports; at every other k the direct reports remain faithful mod 5, so Gram compression costs one artificial direction. A single marked ε-sum recovers it because ε·ε=6 is a unit at 5. At k=1 or 5 it is instead the direct mod-2 reports that truly lose one direction. These are defects of different named readouts, not Fermat prime tests.

The [four-vertex tournament XOR dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/079c54289a5aee9487f90ddc706c6537698822db/abstract-concepts/tournament-switching-plaquettes-rule90.md) gives a second case where one-bit switches turn pair checks into cancellation; the [600-cell link](https://github.com/eliottcassidy2000/math/blob/3bcf4019cdf6bda702d417e54f739f633894d855/research/tetrahedral-ports-600-cell-petersen-rule90-fermat.md) gives the literal Platonic quotient; the [two Smith sheets](https://github.com/eliottcassidy2000/math/blob/1393350b833ad1115c94ce773ce8ee3056807858/research/berggren-orientation-descends-through-two-smith-sheets.md) supply the distinction between a hidden sheet and invariant arithmetic data. Here the 3→2 change is an actual change in the integral lattice, not a change of notation between the two moduli.
