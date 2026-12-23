# Exact all-depth integral Smith decomposition for regular tournament doubling

Ordered session 156/223; pinned crypto-notes manifest directory 000115 (manifest only). Independent integral lattice theorem extending 113–114.

For regular seed T_0 of order n, signed Gram G_0, set E_0=G_0+J-nI (centered offdiagonal defect, diagonal zero, row sums zero). After h dyadic doublings n_h=2^h(n+1)-1. The Gram block identity of 113 says exactly
E_{h+1}=diag(2E_h,0,2E_h).
Thus after h steps E_h consists of 2^h copies of 2^h E_0 and 2^h-1 zero singleton blocks, up to simultaneous permutation. This is an integer identity, not a spectral approximation.

**Theorem.** For every h>=2 the torsion part C_h of the cokernel of the doubled signed skew adjacency is exactly
C_h ≅ (coker(n_h I_n+2^h E_0))^(⊕2^(h-1)) ⊕ (Z/n_h)^(⊕(2^(h-1)-2)).
The full cokernel also has one free Z. At h=1, C_1⊕Z/n_1 ≅ coker(n_1 I_n+2E_0).

## Proof including integral rank-one splitting
By 114, C_h=coker(L), L=I+2G_{h-1}. Let m=n_{h-1} and N=2m+1=n_h. Then
L=B-2J, B=N I_m+2E_{h-1}.
Since B1=N1 and L1=1, the image lattices satisfy im(L)=im(B)+Z1: one inclusion follows from column differences, the other from L1=1. Hence C_h=coker(B)/<class1>. The class of 1 in coker(B) has exact order N, because B^{-1}1=(1/N)1 and B is positive definite (B=L+2J). Moreover sum of coordinates mod N defines a homomorphism from coker(B) to Z/N, and on class1 it takes value m, invertible mod N. This splits the cyclic factor integrally:
coker(B) ≅ C_h ⊕ Z/N.
Now E_{h-1}'s block form yields
coker(B) ≅ (coker(N I_n+2^h E_0))^(⊕2^(h-1)) ⊕ (Z/N)^(⊕(2^(h-1)-1)).
For h>=2 cancel one common Z/N factor; finite abelian group cancellation follows directly from uniqueness of primary invariant factors. No localization, denominator assumption, or coprimality between n_h and the old seed order is required.

## Consequences
Every nontrivial seed-dependent block is replicated exactly 2^(h-1) times. For a DRT seed E_0=0, the formula reduces to (Z/n_h)^(n_{h-1}-1). For a non-DRT seed the entire Smith problem at arbitrarily large doubled size has been reduced to a fixed n×n integer matrix with one explicit scalar parameter. This is significantly stronger than a determinant or eigenvalue recurrence and gives a complete named local obstruction register.

Three historical roots: prior Tate/Smith mirror lattices and saturation, the DRT-to-regular Gram defect exponent families, and absolute-shtuka marked local models versus rational realization. No identification with a global shtuka or open conjecture is asserted.
