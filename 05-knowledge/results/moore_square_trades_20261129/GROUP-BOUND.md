# Every regular group of 56 sheets leaves at least 22,008 squares

**PROVED.** Use a fixed group of order 56 to label every branch of the rooted Moore chart. Let every matching act by right multiplication, in coordinates chosen separately in the different branches. Every triangle-free chart of this form has at least **22,008** physical squares. Thus assigning a more complicated multiplication table, including a noncommutative one, cannot complete these reciprocal trades. The proof uses an abelian quotient even when no single sheet shift commutes with the others. [Cyclic floor and other trade models](ALGEBRA.md)

## Collisions seen in a quotient

For distinct branches write the matching as multiplication by \(g_{ij}\), with \(g_{ji}=g_{ij}^{-1}\). Compare the direct displacement with the 55 products via a third branch. Triangle-freeness keeps the direct displacement distinct from every product. Write \(\rho_{ij}\) for the number of unordered coincident route pairs. Every coincident pair lifts from every one of the 56 source sheets. Each physical square has two opposite pairs of branches. Hence its census is \(28R\), where \(R=\sum_{i<j}\rho_{ij}\). Also \(R\) is even. Each base coincidence specifies a four-cycle of trivial group product, counted by both diagonals even for a nonabelian group.

Let \(A\) be an abelian quotient with kernel of size \(k\). Write \(u_{ij}\) for the quotient of \(g_{ij}\) in additive notation, \(b_i=\sum_{h\ne i}u_{ih}\), and \(\sigma=k\sum_{a\in A}a\). A **good** branch pair has no coincidence. All 56 group elements then occur among its routes. Summing their quotient images gives
\[
    b_i-b_j-u_{ij}=\sigma.
\]
After subtracting \(b_i-b_j\) on every displacement, good edges therefore all have quotient \(-\sigma\). This change adds the same constant to all routes with common endpoints. Since \(2\sigma=0\), all paths consisting of two good edges have normalized quotient zero.

Let \(F\) be the graph of good branch pairs, with \(m\) edges, and put \(B=1596-m\). Write \(c_{ij}\) for common neighbors in \(F\). For a good pair, at most \(k-e\) routes through such neighbors are available, where \(e=1\) if \(\sigma=0\) and zero otherwise. The direct edge occupies one of the \(k\) positions precisely in the first case. For a bad pair, its common good neighbors still have only \(k\) possible full group displacements.

Write \(2m=57a+r\), \(0\le r<57\). By integer convexity,
\[
    \sum_{i<j}c_{ij}=\sum_i\binom{\deg_F(i)}2
    \ \ge W=57\binom a2+ra .
\]
Summing \(\deg_F(i)+\deg_F(j)\le57+c_{ij}\) over all good edges shows \(2W+2m\le m(57+k-e)\). At least \(T=\max(0,W-m(k-e))\) incidences fall on bad pairs, which have capacity \(55B\). Distribute those incidences across their \(kB\) quotient-zero bins. For \(T=kBt+s\), balanced bins minimize collisions, giving
\[
    R\ge\max\!\left(B,\ kB\binom t2+st\right).
\]
The case \(B=0\) is already excluded by the good-edge inequality for the kernels used below. Round the bound up to an even integer and minimize over the 1,597 choices of \(m\). The [integer replay](group_bound.py), run with `python3 group_bound.py`, gives the following physical square floors.

| Kernel size | Sum \(\sigma\) | Guaranteed squares |
|---:|---|---:|
| 14 | zero | 22,008 |
| 8 | zero | 27,216 |
| 1 | zero | 36,680 |
| 1 | nonzero | 36,288 |

The number of Sylow 7-subgroups of a group of order 56 is one or eight. In the first case the quotient by the normal subgroup of order seven has order eight. Every such group has an abelian quotient of order four (factor by a central involution), giving \(k=14\) and \(\sigma=0\). In the second case 48 nonidentity elements have order seven. The other eight must constitute any Sylow 2-subgroup, which is therefore normal. The quotient has order seven, giving \(k=8\) and \(\sigma=0\). These two cases exhaust the common regular-group charts. For an abelian sheet group take the identity quotient for the stronger bounds in the last two rows. Arbitrary permutations of the sheets in each strip can escape this proof.

## Four multiplication tables tested

**FINITE-EXACT.** For each table, 36 seeded runs filled the strips greedily and performed up to 100 strictly improving single-translation sweeps. When installing a new strip, already filled triangles forbid at most 55 group elements, so a triangle-free completion of this greedy schedule always exists. The best square counts in these runs were 795,872 for \(C_2^3\times C_7\) (seed index 26), 799,176 for \(C_{56}\) (16), 799,960 for the affine group of the line over \(\mathbb F_8\) (25), and 801,360 for the dihedral group of order 56 (23). These are attained values, not optima. [Table definitions, seeds, and exact census](group_rows.cpp)

```sh
c++ -O3 -std=c++17 group_rows.cpp -o /tmp/moore-group-rows
for group in binary cyclic affine8 dihedral; do /tmp/moore-group-rows "$group" 36 100; done
```

## Two blocks with arbitrary internal wiring

**PROVED.** Suppose each branch can be split into two sets of 28 sheets so that each matching either preserves or exchanges these sets. Individual bijections within sets may be arbitrary and different on every strip. Any triangle-free chart with this property has at least **18,592 squares**. This quantifies one case of the earlier primitive-transport obstruction and includes charts without a common group law on the sheets. [Primitive holonomy](../moore57_quadratic_tensors_20261125/PRIMITIVE-HOLONOMY-AND-EDGE-SEPARATION.md)

Let \(S\) be the symmetric signed matrix of branch pairs, with zero diagonal and sign \(+1\) for a preserving strip. Set \(E=S^2+S-56I\). For \(i\ne j\), \(E_{ij}\) is the signed excess between the two possible parities of the 56 direct or two-step routes. For each of the 56 starting sheets in \(i\), the more frequent target half has \(28+|E_{ij}|/2\) routes into 28 sheets. There are at least \(|E_{ij}|/2\) pairs of coincident routes, all two-step by triangle-freeness. Summing over \(i<j\) and dividing by two for square diagonals gives \(Q\ge14\sum_{i<j}|E_{ij}|\).

Switch the labels of the halves in branches with odd negative degree. There are an even number of these. Since there are 57 branches, the new negative-edge graph has all degrees even. This operation merely conjugates \(S\) and \(E\) by a diagonal sign matrix. Let \(A\) denote the resulting negative-edge adjacency matrix, \(m\) its number of edges and \(d_i\) its degrees. Expanding \(S=J-I-2A\) gives, off the diagonal,
\[
 E_{ij}=56-2(d_i+d_j)+2A_{ij}+4(A^2)_{ij}.
\]
Every negative edge therefore has \(|E_{ij}|\ge2\), giving a lower bound \(2m\) on the absolute sum. Also the diagonal of \(E\) is zero, so its signed sum above the diagonal is \((\sum_i (56-2d_i)^2-4m)/2\). For a fixed \(m\) this expression is minimized when the even degrees differ by at most two. Write \(m=57a+r\); its lower bound is
\[
 L(m)=\tfrac12\big[(57-r)(56-4a)^2+r(52-4a)^2-4m\big].
\]
For \(m\le663\), \(L(m)\) decreases with \(m\) and \(L(663)=1338\). For \(m\ge664\), \(2m\ge1328\). In all cases \(Q\ge14\cdot1328=18,592\). The minimum of this lower-bound computation does not assert an attaining chart. [Integer replay](group_bound.py)
