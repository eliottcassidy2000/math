# Project 03: ragged offsets recover the tame-fiber determinant charge

**Proved local integral comparison.** The previous [multi-offset comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e68f54f74ec747ec860eb6ccbd0e9c63915eef87/sources/heraclitus-project03-tame-torsion-multi-offset-smith.md) treated equal multiplicities and showed that a rectangular sample can change the Smith profile when multiplicities differ. A Ferrers staircase of actual moment indices uses exactly one moment per jet and restores the disjoint single-root determinant charge at arbitrary multiplicities. It also restores the full Smith profile through residue-characteristic multiplicity p (and without a cutoff if the stride is a unit).

## Source ledger

The [original Project 03 excerpt](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-03/src/P/M35734.lean#L88-L130) first forms q(X)=L X+r and sums the rescaled R_i over the fibers of gamma_i^L. Local fact w220495 gives each offset factor gamma_i^r, w423081 contracts exactly within one powered-root fiber, and w795580 bounds the degree after contraction. The [reading edition main checked for this pass](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/ec7d4a3024773785c58f0df750c826f779a2b979) is unchanged; its latest merge is the stable-class torus guide, not a new integral jet declaration. The following is a separately proved integral reverse measurement model for one fiber, not a theorem claimed in that Lean file. No standalone Lean build or global definition is claimed.

## Statement and proof

Let R be a DVR with uniformizer pi, assume d is nonzero in R, and put e=v(d). Let alpha_i be c units with a common d-th power beta and pairwise distinct residue classes. Choose arbitrary positive multiplicities m_i. The output is the direct sum of the Hasse jets R[X]/(X-alpha_i)^(m_i). Write c_j=#{i:m_i>j}. Measure the jets of precisely the monomials X^(dj+a) for 0<=a<c_j and 0<=j<max_i m_i. Because the roots are distinct roots of X^d-beta over the fraction field, c<=d and the indices are distinct. There are exactly sum_i m_i of them, the minimum for full fraction-field rank.

## Determinant and full small-jet Smith profile

The Ferrers property c_h>=c_j for h<=j permits the unitriangular change from X^(dj+a) to X^a(X^d-beta)^j: each lower term uses an already sampled moment at the same offset. Order rows and columns by grade. The new matrix is lower block triangular; its diagonal grade-j block has entries alpha_i^a (d alpha_i^(d-1))^j for m_i>j. It is d^j times a unit-scaled Vandermonde. Hence the determinant valuation is exactly e sum_i binom(m_i,2), regardless of multiplicities. In particular the map has full rank.

If d is a unit, the whole matrix is unimodular. Suppose instead that the residue characteristic is p>0, the DVR has characteristic zero, and every m_i<=p. The Hasse coefficients of X^d-beta at alpha_i of degrees 1<=k<p are all divisible by d, since binom(d,k)=d binom(d-1,k-1)/k and k is a unit. In these jets each grade-j column is therefore divisible by d^j. After extracting those factors the same block triangular matrix has all diagonal blocks unimodular, so its Smith profile is exactly j e repeated c_j times. This is the union of the single-root profiles in the stated range. Residue characteristic zero always has d a unit, as does equal characteristic p under the assumption d is nonzero in R. In characteristic zero with residue characteristic p and e>0 the multiplicity cutoff cannot generally be made any larger for the formula j e.

## Replay and boundary

For alpha=+1,-1, p=3,d=6 and multiplicities (3,1), staircase moments 0,1,6,12 give Smith exponents [0,0,1,2], versus [0,0,1,1] for the equal-size rectangle 0,1,6,7. Over Z the Smith diagonals are (1,1,3,144) and (1,1,3,24). This is a comparison of different sampling lattices, not an assertion that changing the basis of the rectangular lattice reinstates the staircase profile.

The formula j e can fail already at m=p+1: p=2,d=2,alpha=1,m=3 gives the jet columns 1,2Z+Z²,4Z² in R[Z]/Z³ and Smith exponents [0,0,3], instead of [0,1,2]. The determinant charge still agrees. An exact modular replay checked 132 staircase packets with d=6,20,42 at p=3,5,7. It used representatives x^(p^11) modulo p^12 for residues x in {1,...,p-1}, restricting the p=3 test to both residues, p=5 to all four, and p=7 to all six with multiplicities at most two and sum at most nine. For each multiplicity tuple the explicit matrix entry is binom(dj+a,h) alpha_i^(dj+a-h), or zero if dj+a<h. Integer Smith reduction on the modular representatives suffices because all the exponents tested are below 12.

The open local question is the individual higher invariant factors above the multiplicity cutoff. The determinant law is not a reconstruction of the global shtuka, Frobenius transport, or any conjecture stated in the announcement.
