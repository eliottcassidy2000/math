# Removing a predecessor path leaves an exact positive root-lattice packet

December 10, 2026. [The intrinsic path construction](cyclotomic_intrinsic_path_lattice_positive_self_dual_20261210.md) keeps positivity and transport on a complete divisor board. What is the exact positive cost of **deleting** a complete predecessor? In a path of size qm−1, deleting the spectrum of the path of size m−1 leaves an intrinsic positive lattice isometric to
    A_(q−1)^(m−1) ⊕ Z^(q−1).
Its determinant is q^(m−1), with (Z/q)^(m−1) exact gluing coordinates. For an odd prime q=p and m=p^(a−1), this is a marked positive model for just the two signed primitive charts at order p^a. At p=2 the relative quotient instead selects the single primitive trace chart at order 2^(a+1). It computes the distinguished path form, not a universal minimum over all positive forms on the primitive order.

## Periodic blocks produce the root lattice

Let N=qm and let T be the path adjacency on M=Z^(N−1) with its unit dot product. Put P_i(t)=U_i(t/2), and write G=P_(m−1), H=P_(N−1), F=H/G. The predecessor eigenvalues of T have labels k=q h for h=1,…,m−1. Their eigenvectors on positions j are proportional to sin(π h j/m).

For j=bm+r with 1≤r≤m−1, the corresponding value is (−1)^(bh) sin(π h r/m). If b is even this is the original block. If b is odd it is minus the reversed block, since sin(π h (m−r)/m)=(−1)^(h+1) sin(π h r/m). At the positions j multiple of m it is zero. Therefore the whole predecessor space is obtained by repeating its first (m−1)-coordinate block with alternating identity and minus reversal. An integer vector in that space is exactly such an extension of an arbitrary integer first block. The predecessor lattice S is primitive in M and has Gram q I_(m−1).

Undo the fixed signed permutations in the q blocks, an integral isometry. For each r in the first block the predecessor condition is then a diagonal copy of Z in Z^q with all q entries equal. Orthogonality to it is the sum-zero constraint, i.e. the root lattice A_(q−1). The q−1 positions that are separator multiples of m are not constrained at all. Thus the orthogonal integral complement L has the claimed decomposition. Both S and L are T-stable by self-adjointness of T.

For each coordinate group, the discriminant generator of A_(q−1) can be represented by ((q−1)/q,−1/q,…,−1/q) and has squared norm (q−1)/q≡−1/q mod Z. The diagonal predecessor generator has squared norm 1/q. These cancel in the full lattice. In fact a coordinate basis vector decomposes as the sum of those two generators, so
    M/(S ⊕ L) ≅ (Z/q)^(m−1)
with the two discriminant groups matched by opposite forms. This is a specified integral gluing, not just the product of component determinants.

## The marked primitive polynomial and its trace

The cyclic path map a↦a(T)e_1 identifies M with Z[t]/(H). The elements in L vanish at all predecessor roots, hence a representative polynomial is divisible by the monic G over Z. Conversely any such polynomial has precisely the required spectral support. Thus multiplication by G gives
    Z[t]/(F) ≅ L,     a↦G(T)a(T)e_1.
Under this identification the positive form is balanced for multiplication by t (and by every integer scale of it). If u=P_(N−2) is the full path-reversal twist, its explicit primitive trace is
    ⟨a,b⟩_L = sum_(F(α)=0) a(α)b(α) u(α)G(α)/F'(α).
This follows from the full path's weight u/H' and the two factors of G coming from the embedding, since H'=G F' at a new root. The twist is uG, no longer generally a unit; its norm is q^(m−1), consistent with the root-lattice determinant.

For N=p^a this says the lower-level and top-level marked spectra glue through exactly m−1 p-valued coordinates on the positive lattice, and the top packet by itself carries the corresponding explicit cost. For instance N=9,m=3,q=3 gives A_2⊕A_2⊕Z² of determinant 9. This supplements the [trace-board Smith law](real_cyclotomic_multichart_gluing_exact_smith_20261210.md) with an actual orthogonal positive decomposition. It does not produce a global Frobenius-compatible positive arithmetic surface.
