# Prime-index centered-solid switches: the 3-adic obstruction and an admissible sextuple

**PROVED:** the exact local criterion at 2 and 3, and an explicit prime switch. **CONDITIONAL:** infinitely many switches at radii \((5,13,18)\) under Schinzel–Sierpiński Hypothesis H. This is not a prime-producing result from Dirichlet GRH.

## 1. The two smallest primes see different things

The [shared seed atlas](shared_math_seed_atlas_20261209.md#1-solid-numbers-as-moment-probes-exact) constructs centered switches
\[
 (x-a,y-b,z+c)\longmapsto(x+a,y+b,z-c),\qquad c=a+b,\quad a,b\in\mathbb Z_{>0}.
\]
The index sum is preserved automatically. The cube sum is preserved precisely when
\[
 ax^2+by^2-cz^2=abc. \tag{1}
\]
Thus the centered tetrahedral, cube, and octahedral totals agree on the two sides. For a prime-index switch with all entries greater than \(3\), all six entries must be units at both 2 and 3.

**Local criterion.** At 2 there is a solution of (1) in \(\mathbb Z_2\) with all six entries odd for every \(a,b\). At 3 there is a solution in \(\mathbb Z_3\) with all six entries units if and only if \(3\mid abc\).

* At 2, write the signed weights as \((a,b,-c)\); both the equation \(\sum r_i x_i^2=-r_1r_2r_3\) and unit conditions are invariant under permuting weights with their centers. The weights have either zero or two odd entries. Permute so that the first two, \(A,B\), have equal parity. The third is \(-(A+B)\). The atlas formula at \(t=1\) gives \((B-1,-A-1,1)\), which satisfies (1) even for signed \(A,B\). The first two centers have the opposite parity from their respective radii, and the last center is odd with even radius.
* If \(3\nmid abc\), every radius is a unit. To make both endpoints of a pair units its center must be \(0\bmod3\); otherwise one endpoint vanishes. The left side of (1) is then \(0\bmod9\), whereas the right side is a unit. In fact the contradiction is already visible mod 3.
* If precisely one signed weight \(r_i\) is divisible by 3, set the other two centers to zero and choose \(x_i^2=-r_jr_k\). The two unit weights are opposite mod 3, so the radicand is \(1\bmod3\) and has a unit square root in \(\mathbb Z_3\) by the simple-root form of Hensel's lemma. This solves the signed equation with all endpoints units. If two weights are divisible by 3 then all three are. In that case take \(x=y=1\) and \(z^2=1-ab\), again with a unit square root.

The obstruction cuts out exactly \((a,b)\equiv(1,1),(2,2)\bmod3\). For those radii, a switch of prime indices can only occur if some endpoint is 3. Local solvability at 2 and 3 alone is not prime admissibility.

## 2. A prime switch and a fixed-radius conditional family

Take \(a=5,b=13,c=18\). In the atlas parametrization set \(t=2k+1\); then \(z=65k^2+65k+1,\ x=65k^2+91k+12,\ y=65k^2+55k-6\). In the order \(x-a,x+a,y-b,y+b,z-c,z+c\), the six polynomials have common leading coefficient 65 and the following coefficients and discriminants:

| Linear | Constant | Discriminant |
|---:|---:|---:|
| 91 | 7 | 6461 |
| 91 | 17 | 3861 |
| 55 | -19 | 7965 |
| 55 | 7 | 1205 |
| 65 | -17 | 8645 |
| 65 | 19 | -715 |

At \(k=1\) the prime switch is
\[
 (163,101,149)\longmapsto(173,127,113).
\]
Trial division by \(2,3,5,7,11,13\) certifies all six primes (all are at most 173). The index moment changes are \((\Delta_1,\Delta_2,\Delta_3)=(0,-144,0)\), so the centered tetrahedral, cube, and octahedral changes vanish, while the icosahedral and dodecahedral changes are \(360,648\).

There is no fixed prime divisor of the product of the six polynomials. For \(p=2,3,5,7,11,13\), the respective residues \(k=0,0,0,1,0,0\) avoid zero in every row, by direct substitution. For \(p\ge17\), the leading coefficient is nonzero and all six quadratics together exclude at most twelve residues. These checks also imply that each polynomial is primitive, and none of the discriminants is a square. All six are pairwise distinct, so equality of any two values occurs only finitely often. Consequently [Hypothesis H](https://doi.org/10.4064/aa-4-3-185-208) implies infinitely many switches with six distinct prime entries at these fixed radii.

**Boundary and next test.** The map from signed solid-moment moves to simultaneous prime values preserves the two matching moments and the six endpoint constraints, and forgets all other components of the solid-number representation. The local root-union size is the extra data: single-polynomial irreducibility does not certify simultaneous admissibility. Next, determine which radius pairs admit a locally admissible integral family beyond this one chart. Dirichlet GRH by itself is not used to assert simultaneous prime values of the six quadratics.
