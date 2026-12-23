# Ordered 25/223 — the degree-resolved dyadic inclusion homology

[000207 pinned digit proof](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000207-mod-three-correlation-bound/tex/digit.tex) treats the ranks of Boolean inclusion matrices using Wilson's rank formula. We extract the degree-resolved homology of the associated squarefree graded algebra, rather than any new polynomial-hardness or cryptographic result.

Let E=F_2[x_1,...,x_n]/(x_i²), graded by total degree. For D=2^a≥2 let differential δ be multiplication by e_D, the sum of squarefree degree-D monomials. Then δ²=0 (commutative characteristic two and every nonconstant monomial squares to zero). It raises degree by D, so E splits into D separate complexes by degree mod D.

**Theorem.** The homology H_k=ker(δ:E_k→E_(k+D))/δ(E_(k−D)) vanishes unless
```
|2k−n|<D.
```
In the middle band, its exact dimension is the signed binomial staircase
```
h_k = sum_(j≡k mod D) (−1)^((j−k)/D) C(n,j)
    = (1/D) sum_{l odd mod 2D} ζ^(−lk)(1+ζ^l)^n,
ζ=exp(πi/D).
```
The first sum is only over 0≤j≤n, and it is nonnegative in the stated band. Thus each residue-class complex has homology in at most one degree, not merely a known total rank.

Proof. The source quotes Wilson's inclusion rank theorem for W_(j,k), valid when j≤min(k,n−k): rank over F_2 is the sum of C(n,i)−C(n,i−1) for 0≤i≤j with C(k−i,j−i) odd. For k≤(n−D)/2 this theorem applies to both outgoing W_(k,k+D) and incoming W_(k−D,k) (the latter is zero when k<D). By Lucas, the outgoing inclusion coefficient is odd exactly when the D-bit of k−i is zero. Incoming is odd exactly when that bit is one: for i≤k−D subtracting D toggles that bit, and for i>k−D the bit is necessarily zero. Consequently the two ranks sum to sum_(i=0)^k [C(n,i)−C(n,i−1)]=C(n,k), so h_k=0. Taking complements of subsets transposes the inclusion matrices and gives h_k=h_(n−k), proving vanishing at and above the opposite endpoint. If D>n the band contains the entire grading and the same conclusion holds trivially.

The strict middle interval has length D and therefore contains at most one integer for each residue mod D. Euler characteristic of that residue-class chain, with its sign chosen at degree k, is exactly h_k. The root-of-unity filter averaging over odd l mod 2D equals zero unless j−k is a multiple of D, in which case it is (−1)^((j−k)/D), proving the second formula.

## Precise middle-grade asymptotics
For fixed D, in the interior band as n grows through either parity, let c=cos(π/(2D)). The two leading conjugate Fourier terms give
```
h_k/2^n = (2/D)c^n cos(π(n/2−k)/D)
       + O_D(cos(3π/(2D))^n)
```
for D≥4; the two terms are exact for D=2. Here the error comes from the remaining odd harmonics, whose absolute cosine factors are at most cos(3π/(2D)). The main cosine is positive precisely inside the band. Summing the finitely many grades and evaluating the finite cosine sum gives the total H=sum_k h_k:
```
H/2^n ~ (2/D)c^n cot(π/(2D))    n even,
H/2^n ~ (2/D)c^n csc(π/(2D))    n odd.
```
For even n there are D−1 possible middle grades, for odd n D; this is a literal degree-level parity distinction. For D=2 the even case is entirely degree n/2 and the odd case gives two adjacent grades, with exact constants. This is the remaining homology of the top inclusion operator; it is not an improvement to the source's general correlation theorem.

Replay: directly built all subset-incidence matrices over F2 for 1≤n≤11 and D=1,2,4,8,16. All 385 degree-wise homology dimensions matched the Euler formula (D=1 additionally gives zero homology). Examples at n=10: D=2 gives 32 only in degree5; D=4 gives (164,232,164) in degrees4,5,6; D=8 gives (44,120,210,252,210,120,44) in degrees2 through8. The computation checks rank, not the asymptotic proof.

## Archive joins
- [March tournaplex f-vector hierarchies](https://github.com/eliottcassidy2000/math/commit/9bf3844ee6284c85688c9ee119dbdd09e8c3b79c) distinguishes simplex inventory from different sub-tournaplexes. Our ambient Boolean algebra has binomial dimensions, and the actual degree-D differential concentrates the Euler inventory into one grade per residue class.
- [Rule 90 Pascal spatial-population Smith staircase](https://github.com/eliottcassidy2000/math/commit/76c817d17036beee5c064c1c1226713dc863d0e6) has exact dyadic Smith factors. Here the leading subset-inclusion operator is over F2 only; no integral Smith conclusions are asserted. The common mechanism is Lucas's named digit and the degree staircase.
- [March merged metagraph clique homology](https://github.com/eliottcassidy2000/math/commit/a817d49aa412b1a3c4c45d64197d72a5a851bf0e) computes genuine topological Betti numbers rather than only Euler characteristics. Here Euler determines the homology because the independent vanishing theorem leaves just one possible grade per residue. It is not the topology of that metagraph.
- [Curried Pascal boundary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) records a Pascal response instead of a single endpoint. Here the normalized cosine profile likewise records the entire central band, and the total alone hides its grades.
- Peer [named parity-fiber quadratic wave](https://github.com/eliottcassidy2000/math/commit/6aac6dc07f67d58ef4933f71ba528c4f8a08bdd0) contains an extra signed interference term exactly according to parity. This squarefree-chain calculation gives a different structural source of even/odd prefactors; no actual-prime independence or Gilbreath proof is inferred.

Pure graded linear algebra with Wilson's rank theorem as quoted by the pinned source.
