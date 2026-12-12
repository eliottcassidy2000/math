# The simultaneous twin involution shifts the entire Smith law by three digits

2026-12-12. [Cauchy's six-vertex wild return](https://github.com/eliottcassidy2000/math/commit/860fae056a34cde8f21ac1b0ab275e77a8c4d993) forces the first otherwise-free digit to vanish. The obstruction and its entire remaining Smith law extend to every matching size. This is for odd 2-adic arc weights, not just ordinary ±1 orientations.

## Exact statement

Take m missing pairs, allowing a complete signed weighted comparison between any two pairs. Impose balance, invariance under simultaneously swapping both vertices in every pair, and fix the checkerboard orientation modulo 4. Then the Smith list over the 2-adic integers is:
- m−(m mod 2) unit entries;
- the Smith list of 8X, where X is an **arbitrary alternating m-by-m matrix with X1=0**;
- one additional zero if m is odd.

In particular every nonunit nonzero elementary divisor has valuation at least three. Apart from that shift, the entire nonunit list is exactly the list of a general alternating form on m−1 free coordinates (and the stated forced zeros). Fixing the same-sheet entries arbitrarily in their required residue classes does not reduce that freedom. In the odd case the apparent extra kernel coordinate modulo 2 does not supply a second independent Smith channel.

## Proof by a unit pivot on one sheet

Write the invariant 2-by-2 block between pairs i,j as
```
 [a_ij b_ij]
 [b_ij a_ij].
```
Here a,b are alternating matrices, zero on their diagonals. The allowed checkerboard residues give a+b=4X. Row balance is precisely X1=0; every such X is achieved by b=4X−a with any allowed a fixed. Let p_i be the first vertex of pair i and u_i the sum of the two vertex vectors in that pair. In the unimodular basis (p,u), the form is
```
 [  a    4X ]
 [ 4X    8X ].
```
Modulo 2, a is J+I, so for even m it is a unit matrix. Eliminating it gives residual 8Y with
```
 Y = X−2X a^(-1)X = X(I−2a^(-1)X).
```
The right factor is unimodular and thus Y and X have the same Smith list.

For odd m put the vector v=Σp_i last in the p-chart, retaining p_1,…,p_(m−1). This is unimodular and the retained block a_I is invertible, with I={1,…,m−1}. Write E for its inverse extended by zero to the m-by-m space; write q=a1/2, which is integral since the mod-2 row sums of a vanish. The direct v-to-u entries are zero by balance. After eliminating a_I, the residual on (u,v), divided by 8, has u-block Y=X(I−2EX), mixed column −X E q (the sign is immaterial for elimination), and a zero v diagonal. The mixed column lies in the image of Y because I−2EX is unimodular. Subtract the corresponding combination of u coordinates from v, splitting off exactly one additional zero. This also explains why reading the mixed column in the original mod-2 chart is not the same as reading a new Smith factor.

Finally take a quotient basis with 1 as one coordinate on the m pairs. The balanced X is a general alternating (m−1)-form plus one zero. Thus the claimed possibilities and their distributions reduce to ordinary alternating matrix algebra, not to separate return-dependent cases at each precision.

## Random check and a finite return dictionary

Under Haar lifting of the allowed blocks with balance, X is Haar in the space X1=0. For m=3 the remaining two-dimensional form has a single uniform scalar, and its Smith pair has valuation 3+r with probability 2^(−r−1); this is Cauchy's six-vertex law. In general, write m−1=2k or 2k+1. The probability that all possible nonunit pairs appear at exactly valuation three is respectively
```
  ∏_(j=1)^k (1−2^(−(2j−1))),    or    ∏_(j=1)^k (1−2^(−(2j+1))).
```
For even dimension this is the count of nondegenerate binary alternating forms via the symplectic group. For odd dimension choose the kernel line, count the nondegenerate forms on its even quotient, and divide by the total number of forms. For example m=4 gives 7/8 and m=5 gives 7/16.

So the involution does not merely reduce the number of free bits at one level. It applies a uniform three-digit shift to a full alternating-matrix Smith law while leaving the mod-2 return action on the residual kernel trivial. This precisely locates one wild failure of the odd-order averaging principle.
