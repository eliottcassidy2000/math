# 000060 — Moore cut-size phase as a named complement minor mod 8

Source encounter: [pinned 000060](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000060-quantum-decoding-search-to-decision), README opening scope only. Independent integral quadratic-form geometry of Moore graphs; no quantum decoding analysis.

Extend Shannon's cut-size mod4 law for the Moore parameters d=3,7,57, in the seminar thread. Write n=d²+1 and graph Laplacian L. Its nonzero eigenvalues (odd α, even β) are (5,2),(5,10),(65,50) respectively. Let r=mult(α)=4,28,1520 respectively. For d57 everything is conditional on existence.

## Exact projector phase criterion
Define the rational 2-adic integral projector
P=(L−βI+J/(n/β))/(α−β).
This is the orthogonal projection onto the α-eigenspace: easy verification on the three eigenspaces (β and 0 vanish, α acts as identity). All denominators are odd. Work over Z_2, with standard dot product. Let U=im P, W=ker P; this is an orthogonal unimodular direct sum. U has even norm, because its vectors sum to zero, and rank r. On W the operator L=βI−J/(n/β). Here β=2 mod4 and n/β=1 mod4, so
xᵗ L x mod4 = (sum x) mod2 ∈{0,1}
on W. This follows by reducing the two terms and using xᵗx≡sum x mod2. The parity functional on W mod2 is nonzero, since 1∈W is a nonzero mod2 vector and the pairing on W is perfect. Thus the normalized W Gauss factor is (1+i)/2.

On U, L=αI with α≡1 mod4; the normalized Gauss factor is the sign of the binary quadratic form x↦(xᵗx)/2 mod2 on U/2U times 2^(−r/2). This sign is determined exactly by a named principal projector minor:
choose any set I of r independent mod2 columns of P. They form a Z_2 basis of U, with Gram matrix P_(I,I) because PᵗP=P. The determinant det P_(I,I) mod8 is independent of choice and equals 1 for positive phase, 5 for negative phase (r divisible by4). 
Proof of last assertion: split the even unimodular form into orthogonal rank-two blocks by choosing an odd offdiagonal pairing and performing integral 2-adic elimination. For such block with reductions q1,q2 of half diagonal entries mod2 its determinant is 4q1q2−1 mod8, and normalized binary quadratic Gauss factor is (−1)^(q1q2)/2. Multiplying over r/2 (even) blocks proves det≡5^Arf mod8, hence sign. No classification assumption on the graph beyond its Moore parameters enters this equivalence.

Therefore full normalized loop phase is
Γ = ±2^(−r/2−1)(1+i),
and its ± is the explicit principal-minor residue.
For hypothetical d57, P=(L−50I+J/65)/15 is congruent modulo8 to **minus the ordinary complement adjacency matrix C** (zero diagonal, zero on original edges, −1 elsewhere). Hence choose any 1520 independent binary columns of C and take their principal minor: its ordinary integer determinant is odd, necessarily 1 or5 mod8, and it decides the exact phase. This moves the missing phase to a single named complementary adjacency determinant, not an unspecified quadratic basis. It does NOT prove which residue occurs, nor Moore57 existence.

### Finite odd-minor determinant form
For even order r=1520 and C_I symmetric zero diagonal, Sachs expansion modulo8 keeps only covers with at most two unoriented cycles of length≥3. A perfect matching contributes +1; a cover with exactly one cycle of even length2l contributes 2(−1)^(l−1); a cover with exactly two cycles (both odd or both even) contributes 4 mod8. All other terms vanish modulo8 because each nontrivial unoriented cycle has two direction choices. This provides an entirely combinatorial mod8 witness target on the complementary named minor, alongside the integral projective-shell method. The cover counts on that particular minor remain open.

## Checks on known Moore graphs
Constructed Petersen as Kneser K(5,2); constructed Hoffman-Singleton on two copies of F5², pentagons in one shore/pentagrams in the other and cross edge l=ik+j. Verified degrees and every pair common-neighbor identity. Selected independent columns of P over F2, then evaluated principal determinants modulo8 by odd-pivot elimination:
```
[
  {
    "n": 10,
    "d": 3,
    "rank": 4,
    "I": [
      0,
      1,
      2,
      3
    ],
    "det": 5
  },
  {
    "n": 50,
    "d": 7,
    "rank": 28,
    "I": [
      0,
      1,
      2,
      3,
      4,
      5,
      6,
      7,
      8,
      9,
      10,
      11,
      12,
      13,
      14,
      15,
      16,
      17,
      18,
      19,
      20,
      21,
      22,
      23,
      25,
      30,
      35,
      40
    ],
    "det": 5
  }
]
```
Both are 5, reproducing the negative phase exactly and independently of direct cut enumeration.

### Three archival roots and peer links
* [Compressed Moore projectors and projective coclique trade star](https://github.com/eliottcassidy2000/math/commit/21ef100d9e36025b301dc34f846ffecd0f2cb377): the orthogonal projector is now the exact 2-adic carrier of the unresolved sign instead of just a real spectral compression.
* [Chorded Young Gauss octant](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chorded-young-gauss-octant-collatz-height.md): phase vs magnitude is precisely the octal invariant here.
* [Break-divisor deletion dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/9b3e8f78efc0a2b4994204ad61792b7d3da18ac6/frontier/moore57-break-divisor-deletion-dictionary.md): one must retain the actual chosen principal coordinate minor, not merely dimension.
This directly integrates Shannon's mod4 cut phase, Euclid's sharp pentagon defect cosets, and the peer −8 eigenvector projective plane norm. The latter corresponds to eigenvalue α=65 of L, hence the *odd* projector U: the named order-7 plane equality is in exactly this phase-carrying eigenspace. But its existence is conditional and does not yet force the determinant sign. No existence or nonexistence theorem claimed.
