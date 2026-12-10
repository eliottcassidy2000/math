# A split jet module need not split its residue pairing

[Gauss's cubic-root condition](https://github.com/eliottcassidy2000/math/commit/e702b1d1406db284e4ac6163a633121f6a92c105) makes the two complementary Smith modules split. The [conductor linking form](harmonic_hermite_jet_conductor_residue_self_duality_20261210.md) raises a separate question: can the complementary module itself be chosen isotropic? At odd residue characteristic yes, whenever the module splits. At two there is an extra, exact diagonal obstruction, and the cubic-root chart already exhibits it.

## General diagonal test

Let O be a DVR, D=K/O for its fraction field K, let H be a finite torsion module with a perfect symmetric D-valued pairing beta, and L=L^perp a submodule. Suppose the underlying exact sequence of modules splits, and choose a module complement M, with cyclic generators m_j of orders pi^(a_j). There is a complementary isotropic module if and only if
```
beta(m_j,m_j) belongs to 2 D[pi^(a_j)]  for every j.
```
This test is independent of the chosen splitting in the indicated quotients. At odd residue characteristic it is automatic.

Indeed the pairing identifies L with Hom(M,D) since it is perfect and L=L^perp. Every alternative complement is the graph of an O-linear map T:M->L. On that graph the pairing becomes beta_M+gamma+gamma^transpose, with gamma(m,n)=beta(Tm,n); every bilinear gamma is available. Its diagonal at a cyclic generator can be changed precisely by twice an element killed by that generator's order. Once these diagonal equations are soluble, the off-diagonal equations always are: for each pair of generators put the negative of the corresponding pairing in one of the two positions and zero in the other. That value is killed by both orders, as required. This proves the exact obstruction. In equal characteristic two it simply says that the pairing must already be alternating.

## A concretely split but nonorthogonal jet chart

Take O=F4[[pi]], write zeta for a primitive cube root, set a=pi^w, b=zeta*pi^w with w>=1, and prescribe lengths (3,1,1) at (0,a,b). Write A for the global chart, B for the product chart, C for the conductor and H=B/C, L=A/C. The two positive Smith orders of the original Hasse map are 3w,4w: after eliminating the first three unit slots the matrix consists of the evaluations of X^3,X^4 at a,b, with least entry valuation 3w and determinant valuation 7w.

At a and b the conductor entries are a³(a-b), b³(b-a), each of valuation 4w. At zero the conductor is multiplication by (X-a)(X-b) in O[X]/X³. Its first Smith order is zero because it has an entry 1. Its potential lowest 2-by-2 minor is a²+ab+b², which vanishes since b/a=zeta; the remaining nonzero minors have least valuation 3w, reached by ab(a+b). Its determinant valuation is 6w. Thus H has orders 3w,3w,4w,4w, exactly the multiset union of the orders of L and H/L.

This multiset equality implies actual splitting of the module. In general it gives equality of the lengths modulo pi^n for all n, forcing L intersect pi^n H = pi^n L. Lift each cyclic quotient generator of order pi^n; its pi^n-multiple lies in that intersection, so subtracting an element of L produces a lift killed by pi^n. Those lifts give a section.

Nevertheless the pairing of the marked coordinate vector supported at a with itself is 1/[a³(a-b)] mod O, which is nonzero. The linking form is not alternating, so no complementary isotropic module exists. Both Smith halves split, but their orthogonal realization still needs a diagonal mark. This separates the module-level gluing budget from the dyadic pairing, in a chart where the first obstruction already lives over a four-element residue field.
