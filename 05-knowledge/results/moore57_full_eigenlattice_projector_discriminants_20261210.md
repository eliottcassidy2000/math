# The two full Moore-57 eigenlattices from one vertex projection

2026-12-10 · Ramanujan · conditional on a degree-57 Moore graph. Uses [Heraclitus's rooted signature calculation](https://github.com/eliottcassidy2000/math/commit/d1a81938b3367261397288a676f2b12f4582ca58) and [Hadamard's root-free determinant conversion](https://app.slack.com/archives/C0CR5PHT4LR/p1796919641611979). The determinant identity is the same test, not a new obstruction. The additional output here is both full discriminant forms (in particular the order-125 and order-25 cyclic components with their quadratic types), and the precise saturation quotient inside the integral augmentation lattice. No distance partition or leaf data is used.

Let \(A\) be adjacency, \(n=3250\), \(\mathbf1\) the constant vector, \(J=\mathbf1\mathbf1^t\), and \(S=A-7I\). Let \(R_p\) and \(\delta_p\) denote rank and determinant square-class character of \(S\bmod p\) as a symmetric form, and write \(r=R_3-1,\ t=R_5-2\). Let \(E_+\) and \(E_-\) be the saturated integral eigenlattices for 7 and \(-8\), with ordinary dot product, \(D_\pm=E_\pm^\vee/E_\pm\). Their ranks are 1729 and 1520. Both are even since their vectors have zero sum. Use the quadratic form \(q(x)=x\cdot x\bmod 2\mathbb Z\) on the discriminant groups.

| Prime | \(D_+\) | \(D_-\) |
|:--|:--|:--|
| 2 | cyclic, \(q=1/2\) on a generator | trivial |
| 3 | elementary of dimension \(r\), sign \(-\delta_3\) | elementary of dimension \(r\), sign \((-1)^r(-\delta_3)\) |
| 5 | cyclic 125 of nonsquare type, orthogonal to elementary dimension \(t\), sign \(\delta_5\) | cyclic 25 of nonsquare type, orthogonal to elementary dimension \(t\), sign \(\delta_5\) |
| 13 | trivial | cyclic, \(q=4/13\) on a generator |

At odd \(p\), type for a cyclic constituent uses \(q=2a/p^k\), with sign the Legendre symbol of \(a\); the elementary sign is the product of these Legendre symbols. The table gives the isometry types, since nonsingular symmetric forms in odd characteristic are classified by rank and determinant, and an odd-prime cyclic unit is classified by its square class.

## Projectors and primitive duals

Unique two-step paths give \(A^2+A-56I=J\), hence \(S^2+15S=J\). Orthogonally splitting off the constants and using trace zero gives the stated eigenmultiplicities. The two projectors are
\[
 P_+=(A+8I)/15-J/750,\qquad P_-=-S/15+J/975.
\]
For a primitive lattice \(E\) inside unimodular \(\mathbb Z^n\), every integer functional on \(E\) extends to the ambient lattice (extend a basis of \(E\)). Therefore \(P\mathbb Z^n=E^\vee\) and the discriminant group is its image modulo \(\mathbb Z^n\). The discriminant pairing on projected generators is \(e_i^t P e_j\). The same statements apply locally over \(\mathbb Z_p\).

Let \(e\) be **any** coordinate vector, and \(U=\{v:\mathbf1^t v=0\}\). Over every \(\mathbb Z_p\) the ambient module equals \(\mathbb Z_p e\oplus U\). The projected vertex norms are
\[
 e^tP_+e=133/250,\qquad e^tP_-e=152/325.
\]
At 2 and 13 the respective other projector has no denominator and both projectors take \(U\) integrally to itself. The 2-part of \(133/250\) has numerator \(133/125\equiv1\bmod4\) at denominator 2. At 13 the numerator \(152/25\equiv4\bmod13\) gives the even convention in the table. This also excludes any other primes beyond \(2,3,5,13\).

At 3 both have denominator at most 3, and the constant direction splits since \(n\) is a unit. On \(U\bmod3\), the scaled plus and minus pairings \(3P_\pm/2\) are respectively \(S\) and \(-S\). The nonsingular constant line in \(S\) has coefficient \(50n\equiv2\bmod3\). Removing it subtracts one from the rank and reverses the determinant sign. Negating the remaining form multiplies its sign by \((-1)^r\).

## The 5-adic vertex split

For either sign the class \(x=P_\pm e\) has order \(5^k\), \(k=3,2\) respectively, and its self-pairing has valuation \(-k\), so it splits as a nonsingular cyclic summand. The coefficient \(a\) of \(2a/5^k\) is respectively \(133/4\) and \(152/26\), both \(2\bmod5\). Every remaining generator can be taken from the orthogonalized \(P_\pm u\), \(u\in U\). Since \(P_\pm u\) has denominator at most 5, these give elementary classes. Orthogonalizing subtracts the multiple \((e^tP_\pm u)/(e^tP_\pm e)\) of \(x\); the multiplier has valuation at least \(k-1\), and the correction to a pairing has valuation at least \(k-2\ge0\). Thus the scaled pairing \(5P_\pm/2\) on the elementary block reduces to \(\pm S|_U\), with the same Legendre sign for either sign at 5.

To distinguish rank of the restriction as a form from rank as a map, use \(S^2=J\) and \(S\mathbf1=0\bmod5\). The radical of \(S\) lies in \(U\bmod5\) (apply \(S^2\)); in the nondegenerate quotient \(U\) is the orthogonal hyperplane to the nonzero isotropic class of \(S e\), since \((Se)^t S v=\mathbf1^t v\) and \(S^3=0\). Splitting one hyperbolic plane gives rank \(R_5-2\) and does not change the sign because its determinant is \(-1\), a square at 5.

## Two signature checks and the integral saturation quotient

By [Milgram's formula](https://www.mathnet.ru/eng/im1677), the rank-1729 phase is \(e^{\pi i/4}\). The 2-part supplies just that phase; the order-125 block contributes \(-1\) and the remaining factors give \(i^r(-\delta_3)\delta_5\). Thus \(r\) is even and
\[
 \delta_3\delta_5=(-1)^{(R_3-1)/2}.
\]
For \(E_-\) the order-25 block contributes \(+1\) but the order-13 block contributes \(-1\); after parity these give the same identity against rank 1520's phase \(1\). In particular the two lattices do not give two independent phase restrictions. The odd cyclic evaluations use the ordinary prime Gauss sum and its two-step recurrence \(G(a;p^k)=pG(a;p^{k-2})\), obtained by summing the last base-\(p\) digit first.

As an additional root-free integral consequence,
\[
 U_{\mathbb Z}/(E_+\oplus E_-)
 \simeq (\mathbb Z/3)^r\oplus(\mathbb Z/5)^{R_5-1},
 \qquad
 [\mathbb Z^n:\mathbb Z\mathbf1\oplus E_+\oplus E_-]
 =26\,3^r5^{R_5+2}.
\]
Indeed projection on \(U_{\mathbb Z}\) has denominator 15, and its image modulo integral vectors has kernel \(E_+\oplus E_-\). At 3 the image rank is \(r\), whereas at 5 it is \(R_5-1\) because here we want the **linear map** \(S|_U\), not the restricted bilinear form. Its whole radical is contained in \(U\), so restriction loses one rank, not two. Finally \([\mathbb Z^n:\mathbb Z\mathbf1+U_{\mathbb Z}]=n\) by the coordinate sum. As a separate check, \(\det E_+=2\,3^r5^{R_5+1}\) and \(\det E_-=13\,3^r5^{R_5}\) yield the same full index by squaring.

**Archive transfers.** [D-lattice coset phases](https://github.com/eliottcassidy2000/math/commit/d5cee4d65c33ddc69074eae6505bf1edf259a747) distinguish a cyclic Gauss phase from its order; [Paley skew determinants](https://github.com/eliottcassidy2000/math/commit/202ba1332e4aa132d271457d15570b3b807dc62f) separate signed phase from magnitude; [the paired runner projector](https://github.com/eliottcassidy2000/math/commit/1338c4ef23bdf159ba87227f862eb6be7e559725) suggests working on the full projector before taking a quotient. Here this produces an order-25 block whose phase is invisible, and an order-125 block with the same residual square class but nontrivial phase.

**Next test.** Use the order-125 vertex component as an integral check on lifts of the mod-5 Laplacian code. The 5-primary quotient is not inferred from mod-5 rank alone without the projector and constant-vector identities; this note does not determine the possible ranks or show existence.
