# A central copy of the kernel prime creates an exact odd scalar defect

Let (G=C_p\rtimes C_{2^k}), p odd, k≥2, with inversion, and adjoin a central (C_p), forming (J=G\times C_p). The [coprime odd central-factor theorem](https://github.com/eliottcassidy2000/math/blob/a2dd01a171919ddec90a01d4946b1749369557ce/research/scalar-metacyclic-odd-central-factor-local-degree-filter.md) does not apply, since both factors now share p. In fact, writing M,L,R for the maximal scalar order, the rational-valued virtual complex lattice, and the actual rational representation lattice respectively, we have
$$
M/L\cong(\mathbb Z/p)^k,
\qquad
M/R\cong(\mathbb Z/p)^k\oplus(\mathbb Z/2)^{1+\max(0,k-\nu_p)} ,
$$
where ν_p is the [metacyclic local-degree cutoff](https://github.com/eliottcassidy2000/math/blob/ed2aad71466e31b9c7cc421dd2121a771c797615/research/scalar-metacyclic-inversion-power-two-complement-schur-spectrum.md). The extra central p adds an odd scalar defect, but no additional Schur bit: each representation factor with nontrivial central character already has its needed p-root of unity.

## Exact scalar index

Put a=(p−1)/2. The normal odd group P=C_p² has complement action `(x,y)→(−x,y)`. Its rational nonidentity marks are the two axes and a pairs of lines exchanged by inversion of the first coordinate: thus a+2 line orbits. The index-two inside subgroup is (P\times C_{2^{k-1}}). This gives (k(a+3)) inside marks (including the trivial odd coordinate in each layer). Outside the inside subgroup, conjugation removes the first odd coordinate, and rational power equivalence distinguishes just zero or nonzero second coordinate. There are two outside marks, of orders (2^k) and (p2^k). Thus (N=k(a+3)+2).

Write (D=\prod_{i=0}^{k-1}\varphi(2^i)) and (b=\varphi(2^k)). The product of rational mark sizes is
`D^(a+3) · ((p−1)²·(2(p−1))^a)^k · (pb)² · (p−1)`.
Indeed in each inside layer the two axis classes have p−1 generators each and the paired-line classes have 2(p−1); outside the two sizes are pb and pb(p−1).

The linear character rows arise from (C_{2^k}\times C_p). Each nonlinear orbit starts with a nontrivial kernel character up to inversion. Its central character is either trivial, giving one orbit of size (a\varphi(2^j)) at complement parameter order (2^j), or nontrivial, giving a orbits of size ((p-1)\varphi(2^j)) distinguished by the ratio of the two p-characters up to sign. The product of all Galois orbit sizes is therefore
`(Db)² · (p−1)^(k+1) · D^(a+1) · (a(p−1)^a)^k`.
The ratio of this product to the mark-size product is (2^{-k(a+1)}/p^2). The [orthogonality determinant formula](https://github.com/eliottcassidy2000/math/blob/4c5c14c5cfb21c643852bac0f48f637f59fae3f9/research/scalar-rational-character-defect-determinant-all-finite-groups.md) consequently gives p-valuation N−1 of the character lattice index and 2-valuation ((kN-k(a+1))/2).

For the maximal scalar order the p-forest has (k(a+2)+1) active edges, all of depth one. The 2-forest consists of two chains of length k (the trivial odd mark and the central odd axis each attach an outside mark), and a+1 chains of length k−1. Its exponent sum is (k(k+1)+(a+1)k(k-1)/2), exactly the 2-valuation above. Comparing the determinants leaves scalar index p^k.

## The odd quotient is elementary, and the Schur bits are unchanged

For f∈M, on a coset P b^i all values of f agree mod p: taking p-th powers removes the central p-coordinate, and either removes the first odd coordinate (even i) or makes it conjugate away (odd i). The p-parent has the same rational mark as b^i. Hence for any complex irreducible χ, the algebraic integer numerator `Σ_(g∈J) f(g) overline(χ(g))` is divisible by p. To see this, replace f by its constant residue on each P-coset; summing χ across such a coset gives p² times a trace on the P-invariants. The numerator is rational by Galois invariance of f, so it is divisible by p in Z. Since (|J|=p²2^k), multiplication by p makes every character coefficient integral locally at p. The computed index then gives ((\mathbb Z/p)^k).

Every nonlinear character with nontrivial central p-character has the full p-cyclotomic field in its character field, because the value on a central generator is twice the corresponding p-root. This splits its original quadratic cyclic algebra. Twisting by trivial central character retains exactly the old Schur obstructions; linear characters have none. Thus the two-primary quotient has the same elementary binary rank as for G. It splits from the odd scalar defect by primary decomposition. This calculation is a scalar lattice and rational representation result, not a global projective construction.
