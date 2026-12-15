# Odd central factors filter different metacyclic Schur blocks at different depths

Combine the [quaternion central-factor filter](https://github.com/eliottcassidy2000/math/blob/0fb7a00e6f09bf51fd09e2202fb4c745f86a3d37/research/scalar-quaternion-odd-central-factor-schur-filter.md) with the [metacyclic finite-prime spectrum](https://github.com/eliottcassidy2000/math/blob/ed2aad71466e31b9c7cc421dd2121a771c797615/research/scalar-metacyclic-inversion-power-two-complement-schur-spectrum.md). Let (G=C_p\rtimes C_{2^k}) with inversion, p odd and k≥2. Let A be an odd abelian central factor of order prime to p. For u≥0 let (A_{≤u}) be the product of the primary subgroups of A at primes ℓ for which (v_2(\operatorname{ord}_\ell(p))≤u). Write V for the number of cyclic subgroups, including the trivial one.

The rational-representation defect of (G\times A) splits into **2k+1 copies of the odd scalar defect of A** and an elementary 2-group of rank
$$
B_{\mathrm{real}}+
\sum_{j=\nu_p}^{k-1}V\left(A_{≤v_2(\operatorname{ord}_{2^j}(p))}\right),
\qquad
B_{\mathrm{real}}=\begin{cases}
1&p\equiv1\pmod4,\\
V(A_{≤0})&p\equiv3\pmod4 .
\end{cases}
$$
Here ν_p is the earlier first finite-prime index (v₂(p−1) when p≡1 mod 4, otherwise 1+v₂(p+1)). An empty sum is zero. Even when the original blocks are all of Schur index two, a single central conductor need not eliminate them all or retain them all: they see **different local base degrees**.

## Scalar part

Because the element orders of A and G are coprime, their rational marks form a direct product by CRT on the power exponents. Likewise the Galois orbit-sum character basis tensors, since the cyclotomic fields of coprime conductors are disjoint. At p and 2 the A lattice is a unit change from the full mark lattice and the G scalar order already saturates. At a prime dividing |A|, the G character determinant is a unit and its power map fixes its marks. The local discrepancy is then 2k+1 copies of that from A, one for each mark of G. Their exact odd index and exponent are given by the [abelian scalar formula](https://github.com/eliottcassidy2000/math/blob/a9c805921f7b5f03e266581982d9bb606722a55e/research/scalar-abelian-character-defect-exact-index-and-exponent.md).

## Schur part: relative local degree, not total degree

Take an odd central character of conductor d. Its field Q(ζ_d) is disjoint from the original character fields here and unramified at p. When d>1 it has no real places, killing a real invariant. In the original j=1 block the relevant parameter is −1. The only possible finite invariant is at p, where −1 is a norm exactly for p≡1 mod 4. If p≡3 mod 4 the base residue field is F_p, and scalar extension by Q(ζ_d) multiplies that invariant by the local degree ord_d(p). This yields the stated real-block count, including d=1.

For j≥ν_p the original algebra has a finite invariant 1/2 at p and no infinite invariant. Its base residue degree is (f_j=\operatorname{ord}_{2^j}(p)). After adjoining ζ_d the **relative** local degree is `ord_d(p)/gcd(ord_d(p),f_j)`, since the unramified residue extensions compose by lcm. Thus the invariant remains nonzero exactly when (v_2(\operatorname{ord}_d(p))≤v_2(f_j)). The same criterion follows directly from the ramified quadratic norm test: a nonsquare unit residue becomes square in an unramified extension exactly when the residual degree is even. All other places already split and stay split. For ℓ≠p passage from ℓ to ℓ^a changes the order of p by only an odd factor, and order modulo d is the lcm over its prime-power factors. Counting characters with retained conductors is therefore exactly the V-count in the formula, by duality of finite abelian groups. Independent Schur multiplicity parities give the elementary 2-group; it splits off from the odd scalar loss without needing a choice of integral splitting over any shared prime.

For example take p=3,k=4 and A=C₇. At the real block, the nontrivial central conductor has local degree ord₇(3)=6 and removes the remaining finite obstruction. At j=3 the original residual degree is ord₈(3)=2, so the same central conductor adds relative degree 3 and *retains* that finite obstruction. There are three Schur bits in total. This is an explicit relative local-degree effect, not a claim about the projective interpolation or a global height bound.
