# Ambient lift counts from the height flag, and why its sizes do not suffice

[Hadamard's pointwise stabilizer formula](https://github.com/eliottcassidy2000/math/blob/49da186bf13ac0d6f6def766fe0f555f4ad6c995/research/hadamard-witt-height-marks-ambient-orbit-and-exact-lift-count.md) uses ranks in the physically marked quotient G/H. Those ranks can be read directly from the named height flag and its multiplication-by-p map, without finding an ambient splitting. Mere sizes of the flag layers, even together with the abstract isomorphism types of H and G/H, cannot give the answer.

## Intrinsic rule

Let G be a finite abelian p-group, H≤G, H_k=H∩p^kG, and m_e the number of cyclic summands of exact exponent p^e in G. Define a_e and c_e by
```
a_e = log_p |H_(e−1)/H_e|,
c_e = log_p |pH_(e−1) / (pH_(e−1) ∩ H_(e+1))|.
```
Then the defect rank in Hadamard's formula is **r_e = m_e−a_e+c_e**. All inputs are functions of the named flag. The type of Q=G/H is also available, since |p^k Q|=|p^k G|/|H_k|. Hence |Hom(Q,G)| and the entire lift count require no additional ambient matrix once the flag is known.

Proof. Write E_e=p^(e−1)G/p^eG. The image U_e of H_(e−1) in E_e has dimension a_e. Multiplication by p defines E_e→E_(e+1) with kernel K_e of dimension m_e, and its image on U_e has dimension c_e. Thus dim(U_e∩K_e)=a_e−c_e. To identify the quotient rank, note that multiplication by p^(e−1) gives a canonical isomorphism
```
Q/(pQ+Q[p^(e−1)])  →  p^(e−1)Q/p^e Q.
```
It is surjective and its stated kernel follows by subtracting a suitable p-multiple from a lift of an element sent into p^eQ. Under this isomorphism the map from G[p^e] first lands in K_e: the image of p^(e−1)G[p^e] in E_e is precisely the exact-exponent slot, or equivalently K_e, as checked on cyclic summands. The passage E_e→p^(e−1)Q/p^eQ kills just U_e, because (H+p^eG)∩p^(e−1)G=H_(e−1)+p^eG. The resulting rank is dim K_e−dim(K_e∩U_e), as claimed.

## Same sizes, different lift counts

Take G=C_(p³)a ⊕ C_(p²)b ⊕ C_p c ⊕ C_p d and use
```
H_A=⟨b,p²a⟩,    H_B=⟨pa,c⟩.
```
Both H are C_(p²)⊕C_p; their three nontrivial flag sizes are p³,p²,p, and both quotients are C_(p²)⊕C_p⊕C_p. In A the subgroup pH meets height 1 but not height 2, whereas in B it lies at height 2. More precisely (a_1,a_2,a_3)=(1,1,1) for both; the c triples are (1,0,0) and (0,1,0), respectively. Thus the r triples are (2,0,0) and (1,1,0). The pointwise stabilizer size for A is exactly (p+1)/p times that for B: the factors multiplying the common |Hom(Q,G)| are (1−p^(-1))(1−p^(-2)) and (1−p^(-1))². There is no isomorphism of the flags intertwining multiplication by p, even though their sizes and the end-group types agree.

The [ambient quotient height marks](https://github.com/eliottcassidy2000/math/blob/92d0d6c782c9b64bf7a5d5469b8ec318da0c8add/research/gauss-witt-ambient-quotient-height-marks.md) supply the named kernels, not just their orders. The [atlas's marked lattice principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) asks to preserve the map linking successive layers. And the [Witt residue-tree comparison](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) similarly distinguishes a collision count from its ordered filtration. Here the minimum additional read needed for the stabilizer formula is the rank of multiplication by p from each named flag image into the *next ambient* grade.

Scope: finite abelian p-groups and counts of ordinary ambient automorphisms. This neither selects a distinguished lift nor proves a Frobenius-compatible or cross-prime gluing theorem.
