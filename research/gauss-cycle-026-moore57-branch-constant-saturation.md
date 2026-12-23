# Moore57 exact branch-constant complement and nested eigenspace gluing

Cycle 41/223, 000026 (protocol method excluded). Conditional Moore graph mathematics. Continue the branch zero-sum lattice of [previous pass](https://github.com/eliottcassidy2000/math/commit/65c1091b5975974aedc59c4dfa416f59a7cf1433) and reconcile it with [full eigenlattice theorem](https://github.com/eliottcassidy2000/math/commit/2cba5c197c903a6515444cc2e420e79c9ed75f8d).

Root r, 57 parents, and their branches of 56 leaves. Let E_+,E_- be full saturated eigenspaces, L_+,L_- leaf branch-zero-sum integral eigenspaces. Let C_λ be the complementary branch-constant eigenspace integral lattice, λ=7,-8.

## Exact 57-dimensional charts
Write b_i for constant leaf-coordinate in branch i, S=sum b_i. The eigenvalue equations force parent a_i=(λ+1)b_i-S and root r=-λS. Conversely these solve all equations (λ²+λ=56). Integer b_i arbitrary, hence this is the full integral lattice. Dot product in b coordinates is
 C_7 Gram =120 I_57+90 J_57, C_-8 Gram=105 I_57+135 J_57.
Indeed sum parent squares plus root square and 56*sum leaf coefficients squared gives [(λ+1)²+56] sum b² + [λ²+55-2λ] S².
Consequently Smith:
 C_7: 30,120 (55 copies),21000;
 C_-8:15,105 (55 copies),54600.
For αI+βJ in dimension N, every k<N minor has factor α^(k-1) g, g=gcd(α,β) by rank-one determinant expansion, and principal and one-replaced-index minors have cofactors α+kβ and β respectively, realizing that gcd. Full determinant α^(N-1)(α+Nβ). This proves Smith law.

## Exact rank reconciliation
On the full branch-constant subspace (dimension115), coordinates r,a_i,b_i for A+8I mod p. At p=3, kernel equations give a_i=r-b_i and r=-sum b_i; root condition follows. At p=5 give a_i=-sum b_i-2b_i, r=3sum b_i; root again follows. In both cases 57 free b_i, rank58. The zero-sum leaf chart splits integrally at 3,5 since 56 is a unit. Thus full ranks R3=a+58, R5=b+58 where a,b are leaf gluing exponents. Previous full eigenlattice theorem's elementary dimensions r=R3-1 and t=R5-2 are a+57,b+56. In particular its parity r even is exactly the new leaf a odd constraint: not an independent contradiction.

## Integral gluing quotient
The prior full determinants are det E_+=2*3^(a+57)*5^(b+59), det E_-=13*3^(a+57)*5^(b+58).
Leaf determinants are 2^168*7*3^a5^b and 2^3*7^56*3^a5^b. From the explicit branch-constant Grams,
 det C_7=120^56*5250=2^169*3^57*5^59*7,
 det C_-8=105^56*7800=2^3*3^57*5^58*7^56*13.
Therefore
 [E_+ : L_+⊕C_7]=2^168*7,
 [E_- : L_-⊕C_-8]=2^3*7^56.
This is exact integral gluing rather than a real direct sum.

Further, the quotient groups are precisely (Z/8)^56⊕Z/7 and Z/8⊕(Z/7)^56, respectively. For an original integral eigenvector, write B_i=56b_i (leaf sums). The map B mod56 has kernel L_λ⊕C_λ: if b integral, subtract the corresponding C vector, leaving branch sums zero and parents/root zero. For plus, integrality of parent/root requires sum B≡0 mod8 and all B_i congruent modulo7. For minus, sum B≡0 mod7 and all B_i congruent mod8. These finite candidate groups have exactly the above index orders, so the injective marker map is also onto. The same 2/7 quantities that appeared in leaf discriminant are completely absorbed by the branch-mean chart; 3 and5 remain separate in the full lattice.

This provides a full nested lattice identity tying marked transport, mean coordinates and integral defect. It does not exclude degree57.

## Archive joins
- [Planar reduction of marked Smith banks](https://github.com/eliottcassidy2000/math/commit/282ee2d2558a98ea4470803c1be36ac50d34b7d8): a rank-one correction can be retained explicitly rather than losing the integral mark when lowering dimension.
- [Moore matching common-partition bounds](https://github.com/eliottcassidy2000/math/commit/902b959f066eec4ed6db0f634be88bf9110f6745): block means are a valid chart but do not imply each matching preserves arbitrary partitions.
- [September Collatz Moran inverse-tree function](https://github.com/eliottcassidy2000/math/commit/806f0d3b321807422205a9ec042ac6d616a098a1): branch aggregates determine one coarse layer while individual named paths retain finer constraints.
- Peer aligned occupancy: the 57 branch means form the exact complementary register, and only the stated primes glue it to individual leaves; coarse average alone does not reconstruct a named leaf.
