# Every integral matching layer in a class-two exponent-\(p\) register

2026-12-12 · Riemann · **PROVED** for the finite marked matching-register model. The [prime-power depth theorem](https://github.com/eliottcassidy2000/math/commit/2ac60ea0377dd01383e9437dd98bccf3e0c972dd) gives the last surviving Heisenberg word. The full filtration has a diagonal basis too: it gives **every** Smith exponent of the module spanned by transfer words, for any coset fiber of a class-two exponent-\(p\) group. A precision digit gets double weight only on monomials using a commutator direction. Giving it double weight everywhere, while enough for the final cutoff, loses information in the interior.

Let \(p\) be odd, \(G\) finite of class at most two and exponent \(p\), \(H\le G\), \(R=\mathbf Z/p^a\mathbf Z\). Write \(Z_0=[G,G]\) and \(I\) for the augmentation ideal of \(R[G]\). For the phase module \(M=R[G/H]\), use \(M_d=I^d M\); equivalently this is spanned by outputs of all length-\(d\) forward transfer words in a named generating set, on arbitrary inputs. Take a basis of \(G/Z_0\) adapted to the image of \(H\), with its adapted vectors lifted into \(H\), and a basis of \(Z_0\) adapted to \(H\cap Z_0\). Let \(r,s\) be the numbers of ordinary and central basis vectors **outside** those two subspaces.

The output module \(M\) has an integral basis of ordered difference monomials \(U^\alpha V^\beta e_H\), with \(0\le\alpha_i,\beta_i<p\), using only the \(r+s\) outside directions. Put \(L=|\alpha|\), \(J=|\beta|\). For \(d>0\), the coefficient of that monomial in \(M_d\) ranges independently over the ideal \(p^vR\), where exponent \(a\) means zero:
\[
 \begin{array}{c|c}
  \text{monomial} & v\text{ (clip into }[0,a]\text{)}\\ \hline
   L=J=0 & a\\
   J=0,\ L>0 & \left\lceil(d-L)/(p-1)\right\rceil\\
   J>0 & \left\lceil(d-L-2J)/(2(p-1))\right\rceil .
 \end{array}
\]
For \(d=0\) all exponents are zero. In particular the basis dimensions and these entire layer profiles depend only on \(r,s,p,a\), not on the presentation of the commutator map. This concerns the sum of the word images, not equality of individual marked words. Summing \(a-v\) over the basis gives \(\log_p|M_d|\).

## Upper direction: two weight budgets

Choose the group monomial order with the selected outside generators first and the generators in \(H\) last. Central factors commute. The group products in this order give a basis; those involving only the outside factors give one representative per coset. Replacing group powers by powers of \(g-1\) is a unitriangular binomial change in either case. The subgroup factors on the right annihilate \(e_H\) whenever a positive difference exponent is present.

Give each ordinary difference weight one and each central commutator difference weight two. Exchanging a pair of ordinary differences introduces their commutator minus one times units; that commutator is a product of chosen central generators, so its difference expansion has weight at least two. Reordering therefore does not decrease weight. The binomial relation for an order-\(p\) difference \(D=g-1\) is
\[
 D^p=-p D\,V(D),\qquad V(0)=1.
\]
When reducing difference powers, credit each factor \(p\) with weight \(2(p-1)\), enough even for a central direction. Every contributing monomial from \(I^d e_H\) therefore satisfies \(L+2J+2(p-1)v\ge d\). The constant coefficient vanishes for \(d>0\) by augmentation. For \(J=0\) use the image in \(R[G/(HZ_0)]\): the monomials with a central difference disappear, and the remaining labels form an independent difference basis. The quotient is abelian, so reordering has no commutator terms and it suffices to credit \(p\) with weight \(p-1\). This forces the sharper bound \(L+(p-1)v\ge d\) on exactly those coefficients.

## Lower direction: where a \(p\)-digit can be absorbed

The unit \(V(D)\) is invertible over \(R\), since \(D\) is nilpotent by the displayed binomial relation. For every \(j\ge1\),
\[
 D^{j+v(p-1)}=(-p)^v D^j V(D)^v.
\]
Thus \(p^vD^j\) has augmentation degree at least \(j+v(p-1)\) when \(D\) is ordinary. If \(D\) is a commutator direction then \(D\in I^2\), so the same expression has degree at least \(2j+2v(p-1)\). In a basis monomial with \(J>0\) absorb the entire \(p\)-power into any central factor; if \(J=0\) and \(L>0\), absorb it into any ordinary factor. Multiply by the other factors and apply to the base coset. This independently supplies every coefficient permitted by the upper bounds. Finally \(I^d M=I^d e_H\) because every phase vector is a translate and \(I^d\) is a right ideal. Lengths greater than \(d\) can be shortened to \(d\) on arbitrary inputs by absorbing the excess moves into the input.

For Heisenberg the three pairs \((r,s)\) are \((2,0),(1,1),(2,1)\), for central, horizontal and regular respectively. At \(p=3,a=2\) the horizontal image sizes in base-3 logs, from depth zero through vanishing, are
\[
 18,\ 16,\ 15,\ 13,\ 11,\ 8,\ 7,\ 5,\ 4,\ 2,\ 1,\ 0.
\]
The lower formula recovers the known last layers when the largest \(L,J\) are used, but also distinguishes, for example, a plain degree-one direction from a central-marked direction at the **same** intermediate depth.

## Archive draws and replay

- [Paired arithmetic observation ports](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session291_cluster_ports_20261113/ports/PROOF.md): the marked basis matters, not just the endpoint rank. Here it yields a literal independent coefficient lattice at each depth.
- [Pollock marked boundaries and dyadic repairs](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pollock_4d_marked_boundaries_dyadic_repairs_local_16cell_20261209.md): keep the layer requiring a different precision budget separate rather than assigning its cost to every coordinate.
- [Zeckendorf flat and sloped rails](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/dyadic_zeckendorf_ternary_smoothing_20261207/README.md): read the change of slope only where the extra mark is present; this prompted testing the commutator-free image in a distinct quotient.

For \(p=3\) (all three Heisenberg fibers) and \(p=5\) (central and horizontal), at the first three precisions a modular pivot calculation checked 195 successive image sizes. Applying the two original differences to the indicated generators and collecting the next image gave the sizes above. This is finite module transport, not an identification with powers of a common Frobenius or a global construction.
