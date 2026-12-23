# Arbitrarily many genuine Hadamard-twisted split tensor legs, and exact connector counts

Rotation 77/223 (051). Abstract source theme: composition of labeled actions. No cryptographic action or key-agreement work. Use the explicit 12-site balanced split radical [witness](euclid-crypto050-first-twisted-split-tournament.md), with half-size6 P, orthogonal R=(I+P)⁻¹ B, Q=Rᵀ P R. R has one normalized 4×4 Hadamard block and two signed-permutation slots. In each copy, two positive vertices (indices2,5 zero-based) have no opposite-shore switching twin.

## Exact connector between two Hadamard cores
Up to row/column coordinate permutations the active 4×4 block H/2 is I−J/2. A sign row v remains a sign row after multiplication by H/2 iff it has an even number of minus signs (sum −4,0,4). There are eight such vectors. They are four mutually orthogonal directions modulo global sign.

An active square X of size4 is legal between two cores iff
    XH/2, HᵀX/2, HᵀXH/4
all have sign entries. First two conditions mean every row and column has even minus parity. Applying H/2 to a row flips its sign iff uniform, otherwise leaves it unchanged (up to the fixed permutation). Thus third condition is precisely an even number of uniform rows (column parity after row flips).
Encode rows by even binary words; quotient by 1111 gives F2², uniform rows correspond to zero. Four ordered row cosets must sum to0, giving 4³=64 possibilities and exactly eight sign lifts enforcing column-even. Exactly one zero occurs in 4·3!=24 coset tuples; three zeros impossible (sum nonzero). Thus 40·8=**320** legal 4×4 cross blocks. The legal coset patterns are either four same, or two each of two distinct cosets. Since directions are orthogonal, ranks are exactly 1 (4·8=32 blocks) or2 (6·6·8=288 blocks), never3 or4.

Including the two inactive coordinates on each side yields **320·8⁴·16=20,971,520** legal full 6×6 signed cross matrices X. There are two inactive rows each choosing one of eight active row patterns, two inactive columns each choosing one of eight active column patterns, and their corner any four signs. The conditions on all three transformed cross matrices separate exactly into these cases. Replayed all 4,096 active row combinations, resulting count320 and ranks32/288.

## An infinite family with at least 2r isolated positive sites
Let U={sign rows u of length6 with uR still sign}. It has 32 elements. Exclude the four vectors ±row_i(I+P) for i=2,5, leaving symmetric set U' of 28. For any r≥1 construct a block diagonal connector R_total with r copies of original R, and optional k additional singleton identity coordinates. Let P_total have r named core blocks P. For different core blocks choose any signed cross matrix X=uᵀ v with u,v∈U'. Each of X R, Rᵀ X, Rᵀ X R is sign-valued since it factors as products of the respective sign vectors; the opposite block is −Xᵀ. For each core and new singleton choose arbitrary column uᵀ with u∈U', and among singleton coordinates choose any tournament. P_total skew sign, Q_total=R_totalᵀ P_total R_total skew sign, B_total=(I+P_total) R_total sign. Therefore each produces a balanced split tensor radical on 12r+2k vertices.

The original two positive sites per core remain without ANY opposite-shore switching twin, even across the added blocks. To see this let i be one of them and j an external negative site. On negative sites of i's own core, row i equals row_i(I+P)R. Row j restricted to those sites is ±uR for one of the selected cross/attachment u's. Coincidence up to sign would force row_i(I+P)=±u (invert R), which was excluded. Inside own core there were no candidates already. Thus **at least 2r positive sites are isolated** in the cross-twin graph, no switched doubling. Every even order ≥12 is attainable (r=1), and arbitrarily many independent twisted legs coexist.

Distinct labeled constructions (with marked core blocks and connector fixed) count exactly
    392^binom(r,2) · 28^(rk) · 2^binom(k,2)
within this rank-one cross family. Because uᵀv has exactly two sign-vector factorizations in U' (joint global negation) there are 28²/2=392 options per core pair. Choices determine P_total uniquely; B,Q then fixed. This is a lower bound on all labeled split witnesses and dividing by (12r+2k)! gives a conservative ordinary class lower bound, NOT an exact A000568 count.

## Archive and peer connections
- [Marked orthogonal outsider partitions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-block-orthogonal-partition-capacity.md): compatibility in active blocks cannot be inferred from row counts alone; our exact 320 count weights the overlap class.
- [Orthogonal cut exchange](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/orthogonal-cut-exchange-erasure-repair.md): this is a new example where orthogonal matching leaves a named missing-pair obstruction.
- [Paley split-tournament descent blind spot](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/paley-split-tournament-descent-blind-spot.md): equal local statistics do not force actual global descent; here each copied core retains a genuinely twisted connector.
- Peer [overlapping-shore permutation law](https://github.com/eliottcassidy2000/math/commit/57f0085b1493ce71e655b3f7c8c6e6f087541268) concerns monomial transport; the exact rank1/2 active-cross census is independent of the path length of such permutation gluing.

Open: whether every real split defect connector is a product of embedded normalized H4 rotations and signed permutations with intermediate sign constraints. The present result constructs endlessly many non-doubled split defects while preserving the full signed tournament matrix identities. No proof of Chan–Pak, absolute shtuka or Collatz.
