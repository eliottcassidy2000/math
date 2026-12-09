# The \(3,5,15\) Moore split: Petersen's color carrier, integral mode gluing, and the 6–18–36 hinge

This takes \(3,5,15\) as the spectral-gap labels, not as proposed graph degrees or an untyped list of orbit sizes. It extends [the leg-15 Moore selector](moore_leg15_cube_gate_split_projector_20261204/README.md), [the old midpoint scaffold](cycle_simplex_axes_20261206/README.md), [the rooted simplex transition](rooted_moore_simplex_berggren_zsigmondy_27_20261208.md), [Petersen's bypass colors](a5_tournament_relay_petersen_20261208/README.md), [the marked prime hexagon](prime_hexagon_duality_square_twin_wheel_20261208.md), and [the stable 12/18/36 attachment study](simplex_spc_toda_order_and_stable_split_20261208.md).

## 1. The physical \(3\to5\): three root choices inside five global colors

Write Petersen as \(KG(5,2)\). Each edge is two disjoint duads and hence has a unique omitted label. For each of the five omission colors, the edges of that color are exactly the three pairings of the other four labels. They form a matching on the six vertices not containing that color. Thus \(15=5\cdot3\) is the cardinality of one precise relational carrier: five bypass labels with three pair choices each. It is not a conversion of a degree into a dimension.

There is a stronger local-to-global test. Choose a root duad \(R=\{u,v\}\) and call its complementary three labels W. In the subgraph formed by just the three colors in W, the components are exactly:
- the root star \(K_{1,3}\), joining R to the three duads inside W;
- a six-cycle on the six duads with one letter in R and one in W.

Indeed there are no additional edges of the three retained colors incident with a W-duad. On the six cross-duads disjointness joins opposite R letters with *unequal* W letters: this is \(K_{3,3}\) minus a matching, hence \(C_6\). The missing two colors u,v give the six remaining edges, two for each W-duad, attaching the disjoint star to the cycle. This is true at every root. Thus the cubic Moore closure is seen by a **three-color neighborhood that already contains the \(K_{3,3}\) minus matching belt**, and the two other global colors are the additional attachments. This is a literal three-to-five count on Petersen. It is separate from the analogous flat-to-Platonic fold and from three forward Berggren letters.

The rooted vertex plus its three neighbors is the affine tetrahedron of the earlier spectral construction. Removing the root leaves the regular triangle. The same construction at the degree-two pentagon gives a rooted triangle and an unrooted segment. The lattice-point denominations on the rooted simplices are degrees 2 and 3. This accounts for the two low ranks without turning either 3 or 5 in the spectral test into an asserted simplex degree.

## 2. Spectral candidates: the punctured 3/5 square plus one exceptional chart

In the diameter-two Moore identity \(A^2+A=(d-1)I+J\), the sum-zero roots are \((-1\pm t)/2\) with \(t^2=4d-3\). If t is irrational their multiplicities agree, and trace forces degree 2, the pentagon. Otherwise the multiplicity difference satisfies \(t(f-g)=d(d-2)\); since \(16d(d-2)=t^4-2t^2-15\), we need \(t\mid15\). The nontrivial integer labels \(3,5,15\) are precisely the three nonempty supports in the square of factors 3 and 5: the separate factor 3, the separate factor 5, and both. The omitted label \(t=1\) gives the boundary graph \(K_2\) of diameter one. Put back this boundary and the nonsplit \(d=2\) chart, and the bookkeeping has five states; it does not manufacture a fifth regular solid. For the three genuine integral labels, the degree list is \(3,7,57\); only the first two exist unconditionally, and degree 57 still concerns a candidate adjacency matrix. See [Hoffman–Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) and [Less is Moore](https://arxiv.org/abs/2610.04815).

One can now say exactly what it means to combine the local factors 3 and 5. Set \(r=(t-1)/2\), \(s=r^2+1\), and \(B=A-rI\). The three full eigenvalues of B are \(0,-t,s\), since \(d=r^2+r+1\). The gaps from the principal root are \(s,s+t=(r+1)^2+1\), with \((s)(s+t)=d^2+1\). Directly
\[
 B^2+tB=J,\quad BJ=sJ,\qquad
 B^k=(-t)^{k-1}B+\frac{s^{k-1}-(-t)^{k-1}}{s+t}J
 \quad(k\ge2).
\]

| gap \(t\) | degree \(d\) | spacings \(t,s,s+t\) | what 3 and 5 see |
|---:|---:|---|---|
| 3 | 3 | \(3,2,5\) | Mod 3 the two nontrivial roots coalesce; mod 5 just the principal and negative roots do. |
| 5 | 7 | \(5,5,10\) | All three roots coalesce mod 5. |
| 15 | 57 | \(15,50,65\) | The two-root collision mod 3 and the three-root collision mod 5 both occur. |

At 5 in the last two rows \(B^2=J\ne0\), \(B^3=0\bmod5\). Hence there is **exactly one length-three Jordan block** (rank of \(B^2\) is one), and no larger block. But the repeated-prime test separates the cases at the next depth: for Hoffman–Singleton \(B^3=25B\) integrally; for degree 57 \(B^3=225B+35J\equiv10J\pmod{25}\). More generally the common 5-adic valuation of all entries of \(B^k\) (the valuation of their gcd) for \(k\ge2\) is \(k-2+[k\text{ odd}]\) in degree 7, and always \(k-2\) in degree 57. This follows from the displayed coefficients: compare nonedge and edge entries, and in degree 57 the numerator of the scalar coefficient has unequal 5-adic valuations on its two terms. At 3 in rows with \(3\mid t\) the constants split from the augmentation module (order \(d^2+1\) is prime to 3); on the augmentation module the reduced operator is nonzero with square zero. Nonzero follows since a scalar adjacency on that module would force constant off-diagonal entries on the whole space. Thus the 3 and 5 cases are a genuine two-mode versus three-mode return, not merely two divisors written in different colors.

## 3. One missing comparison: the integral cubic algebra

Work with the order generated by the adjacency on all three eigenspaces, not the full endomorphism order. For any \(t>1\) in the table its evaluation image in \(\mathbb Z^3\) comes from integral quadratics in B. A desired tuple \(y=(y_0,y_-,y_+)\) at \(0,-t,s\) requires
\[
 t\mid y_--y_0,\quad s\mid y_+-y_0,\qquad
 s+t\mid v-u,\quad u=(y_0-y_-)/t,\ v=(y_+-y_0)/s.
\]
This is the exact second divided-difference condition. Simply checking all **pairwise** comparisons replaces the last test by \((s+t)/g\mid v-u\), where \(g=\gcd(s,t)=\gcd(5,t)\), since \(4s=t^2-2t+5\). Therefore **Petersen needs no extra interpolation digit beyond the three pairwise comparisons; both five-bearing labels need exactly one extra base-5 digit**. Example: \(y=(0,0,10)\) passes pairwise comparisons in degree 7 but fails to be an integer polynomial; \(y=(0,0,650)\) does so in degree 57. This is a new specific realization of the earlier lesson about a distinct-prime hexagon versus a repeated-prime diagonal comparison.

Equivalently the evaluation cokernel has invariant factors
\[
 C_g\oplus C_{\,t\,s(s+t)/g}.
\]
Indeed one unit row splits off and the remaining two-by-two interpolation matrix has entry gcd g and determinant of absolute value \(ts(s+t)\). Thus the three carriers are \(C_{30}\), \(C_5\oplus C_{50}\), \(C_5\oplus C_{9750}\). At 5 the second and third carriers are \(C_5\oplus C_{25}\) and \(C_5\oplus C_{125}\), respectively: the same mod-5 Jordan type is not an integral identification. This computes the ring generated by A, not the critical group or a proof that a 57-regular graph exists.

## 4. Why the hinge is exactly \(6\to18\to36\)

The degree/spectral-label midpoint is a triangular number:
\[
 m(t)=\tfrac12(t+d(t))=\frac{(t+1)(t+3)}8
     =T_{(t+1)/2},\qquad
 d(t)-t=2T_{(t-3)/2}.
\]
At t=3,5,15 the midpoints are \(3,6,36\), and the corresponding lower triangular markers are \(0,1,21\). The intermediate 18 is the midpoint of \(3(5,7)=(15,21)\), only the linear dilation. The actual spectral pair at the same enlarged t is \((15,57)\), with midpoint 36. The equality is forced specifically at \(t=5\):
\[
 m(3t)-6m(t)=\tfrac38(t-5)(t+1).
\]
Thus **5 is the only positive t where tripling the spectral gap doubles the linearly dilated midpoint**. This gives the \(2,3,6,18,36\) ledger two different origins: the rooted low-rank simplices 2 and 3 and the critical budget rank 6, then the two routes from 6 to 18 and 36. It does not make 18 and 36 Moore degrees.

The spectral meaning of the failed linear route is also exact. On the centered subspace the correct triple-gap map is \(A\mapsto3A+I\), not \(3A\): it sends \((2,-3)\mapsto(7,-8)\). On the constant line of Hoffman–Singleton it sends 7 to 22, not 57. The missing principal correction is **35**, identical to the surviving J coefficient in \(B^3=225B+35J\). No integer polynomial of the old adjacency with those two prescribed eigenvalues can send the principal 7 to 57: the old eigenvalues 7 and −3 coincide mod 10, while the proposed 57 and −8 do not. Even formally adding \(35J/50\) gives only a rational matrix acting on the wrong multiplicities and vertex count, not a construction of degree 57.

## 5. What survives comparison with smooth Poincaré

The simplex score exponents satisfy \(1/2+1/3+1/6=1\) and \(1/18+1/36=1/12\). These are exponent budgets. Tying the 18/36 indices instead gives \(1/36\), though locally at index 2 the tied shelf is \(19+37=56\), which repairs the first critical gap \(61=3+1+1+19+37\). Independently the hidden +1 in a Toda bracket makes the \(2,3,6\) inputs land in degree 12; only the degree-2-middle orders are legal, and the output is zero in the 12-stem. Those moves and the numerical repair have proofs in the earlier companion note but are not the same operation.

The precise smoothing contrast is in [Isaksen–Wang–Xu, Table 1](https://www.numdam.org/item/10.1007/s10240-023-00139-1.pdf#page=7): 6 and 56 have nonzero stable classes but no exotic smooth sphere, for different reasons (Kervaire test and image J respectively); 12 and 61 have zero stable stem. Meanwhile \(\Theta_{18}=C_8\oplus C_2\) and \(\Theta_{36}=C_2\oplus C_3\). In the actual stable product the 18+18 part cannot produce the 3-primary class at 36; squaring loses at least eight of the sixteen starting states. By [Wang–Xu](https://annals.math.princeton.edu/2017/186-2/p03) and [Behrens–Hill–Hopkins–Mahowald](https://arxiv.org/abs/1708.06854) the familiar positive list in the tested range is \(1,2,3,5,6,12,56,61\), with dimension 4 not settled and no claim here of exclusion in all larger even dimensions. The unrooted radius-two Moore dimensions \(1,2,6,56\) sit inside that list (56 conditional as a Moore value); retaining the root gives \(2,3,7,57\) instead. This is a concrete warning that the overlap does not survive even an innocent change of what is rooted.

The stronger common principle is not numerical matching: distinct local pairwise returns can glue without anything missing, while a same-prime triple comparison can require a second integral digit. Petersen already displays the visible 3→5 labels; the \(t=15\) test specifies what gets combined downstairs, and the arithmetic loss in smooth composition says what cannot be carried over just by assigning the same dimensions.


## Spinor continuation: an actual 3–5–15 assembly

[The Fermat spinor gate](fermat_bott_petersen_spinor_gate_20261209/README.md) realizes the fifteen Petersen edges as (A_5) involutions in five commuting triangles, then uses that same Platonic group locally over the Fermat ring. A marked projective order-five witness yields a proper divisor and an explicit new primitive triple at the same hypotenuse. In the (F_5,F_6) controls order fifteen is carried across two CRT components even though neither field alone has it. This is a separate arithmetic realization from the diameter-two spectral-gap calculation.
