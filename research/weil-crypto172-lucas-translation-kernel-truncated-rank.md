# Lucas translation boards: exact binomial rank and disjoint binary tensor homology

2026-12-23 · cyclic session 53/223 · 000172.
[Pinned README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000172-circuit-bounds-hard-in-frege/README.md) read in full. We take only the elementary finite-field polynomial observation as inspiration. This note studies public mathematical evaluation matrices, not masking, generators, circuit constructions, security, or proof lower bounds.

Let q=p^m, and any P(T)=Σ_{0≤d<q} c_d T^d∈F_q[T]. Form the q×q translation board K_xy=P(x+y), x,y∈F_q. Write d=(d_1,…,d_m) in base p, set d!_dig=∏d_i!, and R=F_q[z_1,…,z_m]/(z_i^p).

## Exact finite-field dictionary

**Theorem 1.** rank K = rank of multiplication in R by the complementary-digit polynomial
F(z)=Σ_d c_d d!_dig z_1^(p−1−d_1)…z_m^(p−1−d_m).
The same rank holds for P(x−y).

Proof: evaluation on all field elements is the invertible degree<q Vandermonde transform on each side. The coefficient board of P(X+Y) at i,j is c_(i+j) binom(i+j,i) (zero outside the range). Lucas's rule, elementary by expanding (1+T)^(p^l)=1+T^(p^l), says this is zero on digit carries and otherwise c_d∏binom(d_l,i_l), where d=i+j digitwise. Multiply coefficient-board row and column by their invertible digit factorials. The nonzero entry becomes c_d d!_dig. Reverse row addresses by the digit complement p−1−i. The resulting matrix is exactly multiplication by F in the monomial basis of R, since output index equals input j plus the complementary digits of d. Using x−y only multiplies each column by (−1)^j. QED.

For a monomial the rank is ∏(d_i+1), the number of Lucas submasks. The dictionary retains the entire truncated-polynomial multiplication, rather than merely counting separate monomial ranks.

## Binomial formula for all primes

Suppose F is a sum of two distinct monomials with nonzero coefficients, exponents a,b. Write c_i=min(a_i,b_i), N_i=p−c_i, and extract z^c. Multiplication first projects to the smaller box z_i^{N_i}=0 and afterward embeds it injectively into R by z^c. Thus the rank is the rank of multiplication by z^(a−c)+λ z^(b−c) in the smaller box, with λ≠0 (scaling does not matter). The two remaining support sets A,B are disjoint.

If one exponent is zero, the remaining Laurent-free polynomial is a unit, rank ∏N_i. Otherwise use the following exact formula. On the A-factor let M_A be multiplication by z^u, u=a−c restricted to A. The ranks of powers are
r_j(A)=∏_{i∈A} max(N_i−ju_i,0), j≥0.
Consequently # Jordan blocks of length ℓ is g_A(ℓ)=r_(ℓ−1)−2r_ℓ+r_(ℓ+1), similarly for B. All blocks are purely coordinate chains. The full rank is
(∏_{i outside A∪B}N_i) Σ_{ℓ,h} g_A(ℓ)g_B(h)[ℓh−min(ℓ,h)].

Proof: on a pair of chain blocks, the operator is multiply by X+λY in F_q[X,Y]/(X^ℓ,Y^h). Its cokernel is the quotient by X+λY, of dimension min(ℓ,h) by substituting X=−λY. Thus no modular Jordan-binomial assumption is needed; the rank is independent of λ and the characteristic once the chain lengths are specified. Sum over all blocks. QED.

For q=9: F=z1+z2 has rank6, F=z1²+z2² has rank4. They are the complementary boards for two sparse polynomials with exponents {7,5} and {6,2}, respectively (up to invertible digit factorials). Knowing only two monomial ranks is not the same as knowing the paired formula.

## All numbers of disjoint binary terms

At p=2, suppose the complementary terms share common monomial z^c, and after extraction the remaining supports A_1,…,A_t are pairwise disjoint and nonempty, sizes s_j. Let f unused free variables remain outside c and the supports. Then exact rank is
2^f [2^(Σs_j)−∏_j(2^s_j−2)]/2.

Indeed in the square-zero algebra every positive-degree monomial squares to zero, so the sum is a differential (its square vanishes in char2). On a local factor with s_j variables, multiplication by its full squarefree monomial has rank1, one length-two chain and 2^s_j−2 singleton homology directions. The tensor differential is the sum of the individual maps. To see homology factors without invoking a theorem, split each block into its two-step chain and singleton complexes. Tensor a contractible two-step chain with any other complex: its usual contracting homotopy tensored with identity is still contracting because cross terms cancel in characteristic two. Consequently only tensors of singleton homology directions survive, totaling ∏(2^s_j−2); multiply by 2^f for unused factors. Rank follows from dim homology = dimension−2rank. If a residual constant exists instead, the unit case applies.

Example: three disjoint pairs of variables, six coordinates. F=z1z2+z3z4+z5z6 has homology dimension8, rank28 on the 64-dimensional box; compare two disjoint pairs rank6 on a 16-box. In the original field-size64 translation matrix one such polynomial is T^60+T^51+T^15. Three local rank contributions alone give 3×16=48, not 28. This is a precise overlapping parity geometry where named support matters even after taking rank. It does not identify the 64 tournament tilings or establish a theorem about Fermat primes.

## Archive connections

- [One-center Witt chart Hasse-jet erosion](https://github.com/eliottcassidy2000/math/blob/main/research/witt-rectification-one-center-hasse-jets-lucas-erosion.md): digitwise submask order controls when a chart derivative hits a boundary; our complementary-digit algebra turns all submask derivatives into a single multiplication rank. No global shtuka descent.
- [THM-2043 period14 parity–Hasse completeness](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-2043-period14-parity-hasse-jet-completeness.md): nilpotent local coordinates complete only their reduced information. Here Vandermonde plus digit factorials give a complete rank reader on F_q, likewise not integer magnitudes.
- [Session201 digital graph obstruction](https://github.com/eliottcassidy2000/math/blob/main/session201/digital-graph-obstruction/PROOF.md): finite linear digit recurrence does not make the integer graph regular. Our finite digit box has an exact rank reduction, not a transfer to unbounded Collatz or Gilbreath.
- [Peer p-colored tournament oval cap](https://github.com/eliottcassidy2000/math/blob/33e5babb05a844ff6c6cb69a786e228e1db118fb/research/littlewood-crypto176-prime-colored-tournament-oval-chart-cap.md): separating nilpotent chart rank from modulus is critical there. Here exact digit truncation and coefficient characteristic determine distinct two-term chain lengths, with binary square-zero homology a separate special case.

## Controls

Direct Lucas coefficient matrices reduced independently over F_p:
p=2, m=2: 6 binomials
p=2, m=3: 28 binomials
p=2, m=4: 120 binomials
p=2, m=5: 496 binomials
p=3, m=2: 36 binomials
p=3, m=3: 351 binomials
p=5, m=2: 300 binomials
p=7, m=2: 1176 binomials
All 2,513 binomials match integer chain-block formula. 1,001 additional binary shared-factor/disjoint-residual families through seven digit positions match the homology formula. Separately, 200 full evaluation matrices over actual F_(2^m) for m=2..6 were independently reduced with finite-field multiplication and compared to truncated binary-box matrices, for arbitrary sparse supports. All matched. The full-field checks use irreducible moduli X²+X+1, X³+X+1, X⁴+X+1, X⁵+X²+1, X⁶+X+1.

Reproduce coefficient controls: for each pair 0≤d<e<p^m, form M_ij = [i+j=d] product binom(d_l,i_l) − [i+j=e] product binom(e_l,i_l), reduce mod p by Gaussian elimination, and compare with the formula above. The binary multi-term test uses z^c times unions of disjoint coordinate subsets; compare the analogous coefficient board with the predicted homology rank.

Open: three or more disjoint residual terms in odd characteristic lead to a genuine quotient by a hyperplane of a multivariate truncated box, with modular multinomial dependencies. Overlapping residual support at p2 also requires more than the local homology factors. No masking or circuit results are being asserted.
