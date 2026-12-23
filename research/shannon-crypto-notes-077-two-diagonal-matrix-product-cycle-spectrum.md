# Two diagonal banks of random matrix products: exact cycle-spectrum law

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000077-key-agreement-from-triangle-detection/README.md. Transfer only the abstract diagonal of a matrix product and two named row/column pairings; no cryptographic computation or attack.

Let X,Y,Z be independent uniform n×n matrices over F_q, condition on rank(Y)=r. Let π be a permutation of [n], and read the usual diagonal of XYZ and the π-diagonal (row π(i), column i). We determine the probability that all these named entries vanish.

Given Y, rows v_i of XY are independent uniform in its r-dimensional rowspace. Conditional on these rows, independent columns of Z yield probability q^(−dim span(v_i,v_π(i))) for both entries in column i to vanish. Reduce rowspace to F_q^r, and put K(v,w)=q^(−dim span(v,w))/q^r, indexed by vectors v,w∈F_q^r. Then
    Pr(all zero | rank Y=r) = Π_{cycles C of π} tr(K^|C|).
This includes fixed points automatically (one repeated entry). The factorization follows by summing each cycle's labels independently. For r=0 probability1. For r>=1 K is positive semidefinite: q^(−dim span(v,w))=E_z[1_{v·z=0}1_{w·z=0}], a Gram matrix. Its nonzero eigenvalues have an explicit small description.

Partition the vector index set into zero and its L=(q^r−1)/(q−1) nonzero projective lines, each of size q−1. K constant on each block, so all within-line contrasts vanish. On contrasts between lines the eigenvalue is (q−1)^2/q^(r+2), multiplicity L−1. On functions constant across nonzero vectors and separately at zero, the 2×2 matrix is
    [[q^-r, (1−q^-r)/q],
     [q^(−r−1), q^−2+(q−2)q^(−r−1)]].
It has two positive eigenvalues (det positive for every r>=1). These are all remaining modes. Thus the entire two-bank probability requires only powers of two scalar eigenvalues and the projective contrast eigenvalue, even when the underlying index space is huge. Unconditioned law follows by averaging over rank Y.

## Sharp odd/even diagonal cycle extremum
Among derangements on n>=2 (no shared entries), probability is minimized uniquely in cycle-type by one n-cycle. Maximum cycle-type consists of all transpositions if n even, and one 3-cycle plus transpositions if n odd. For r>=1 strictly except when types coincide. Proof: positive eigenvalues imply tr K^(a+b)<(tr K^a)(tr K^b), so merging cycles always decreases probability. For maximum, split each length>=4 into 2 and length−2, increasing probability. If two 3-cycles remain, replace them by three 2-cycles using (tr K³)^2<(tr K²)^3 by strict monotonicity of l_p norms for a vector with at least two positive coordinates. This establishes both extrema.

Example q2,r1: K=[[1/2,1/4],[1/4,1/4]], trace powers at 2,3,4,5 are 7/16,9/32,47/256,123/1024. In n4 the two-pair bank has all-zero probability49/256 versus n-cycle47/256; n5 pair+triple gives126/1024 versus n-cycle123/1024. Thus perpendicular/reflected diagonal matching versus long winding relation has an exact, strictly nontrivial probability cost. The distinction is a cycle-type invariant, not an assertion that every arbitrary square matrix identity is a tournament identity.

## Three archive roots
- [borrowed-witness-half-spokes-and-cut-conflict-cycles.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/borrowed-witness-half-spokes-and-cut-conflict-cycles.md): shared witness cycles arise when paired diagonal rows consume the same physical resource; here independent conditional columns give an exact cycle product.
- [crt-clock-marginal-cycle-fault-budgets.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-clock-marginal-cycle-fault-budgets.md): trusted clock marginals differ by cycle flows, while the current matrix bank retains every cycle length via distinct trace powers.
- [acyclic-fold-chambers-triangle-and-long-cycle-gluing.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/acyclic-fold-chambers-triangle-and-long-cycle-gluing.md): missing acyclic chambers change the triangle gluing defect, and our 2/3-cycle extremizers explicitly quantify the odd/even cycle boundary.

Peer connection: matching seam and odd-cycle tower decoder studies preserve partners rather than treating two rows as a single marginal. This is a pure finite matrix multiplication dictionary for two named diagonals; no general complexity or arithmetic theorem follows.
