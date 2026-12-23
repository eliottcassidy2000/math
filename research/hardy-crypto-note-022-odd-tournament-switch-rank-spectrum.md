# Cyclic 57/223 — 000022: the entire binary rank spectrum inside every odd tournament switch class
Source: [pinned obfuscation opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000022-io-from-lpn/README.md), high-level equivalence metaphor only. Independent exact tournament geometry; no LPN, cryptanalysis, or obfuscation construction.

Let n=2s+1 odd, W=1^perp the even-weight subspace of F2^n, and q(x)=C(wt(x),2) mod2. For adjacency matrix M of a tournament, cut-switch by x adds x1^T+1x^T. Restriction of its bilinear form to W×W gives B, literally unchanged under every switch. In the decomposition W⊕<1> every matrix in its labeled switch class has form
    [[B,u],[u^T,t]], t=s mod2,
with u running bijectively over the 2^(2s) covectors of W. Indeed polar form on full space has radical <1>, forcing the equal off-diagonal columns/rows; adding switch x changes u by its restriction to W, with only global-complement ambiguity.

## Exact histogram
Let r=rank B, h=2s-r, d=r-s, C=2^(2d). Let ε=+1 for n=1,7 mod8 and −1 for n=3,5 mod8, the split sign of quadratic q restricted to W. Put Z=2^(2d-1)+ε2^(d-1) for d>0; when d=0 put Z=1 (split only). Let Z_t=Z if t=0, C-Z otherwise. Then the 2^(2s) labeled cut switches have rank distribution exactly:
    rank r:     Z_t
    rank r+1:   2(2^r-C)+(C-Z_t)
    rank r+2:   2^(2s)-2*2^r+C.
No other ranks occur. Remarkably the distribution depends only on r and n, not on the remaining internal tournament type.

Proof: write K=ker B and L=ker B^T. Since B+B^T is nondegenerate on W, K∩L=0. Each has dimension h; intersection of row and column spaces hence dimension 2r-2s=2d. Elementary row/column elimination of B to rank-r identity leaves a zero residual block with a row and column border. A border outside both spaces adds 2 rank; outside one adds 1. Inside both, choose z with Bz=u; extra Schur scalar is t+u^Tz=t+q(z). Independence of the choice follows from u annihilating K. The condition u in row space means k^TBz=0 for every k∈K, equivalent to polar orthogonality to K since Bk=0. Thus z runs precisely over K^perp_q/K, a nondegenerate quadratic quotient of dimension 2d and unchanged split sign (K totally singular). Its zero count Z is the usual quadratic Gauss sum. This gives the three exact histogram entries.

## Across switch classes
In fact each labeled switch class corresponds bijectively to B representing q|W: arbitrary such B and arbitrary border u lift to the prescribed q on the whole space. The [full singular-kernel rank formula](https://github.com/eliottcassidy2000/math/commit/dc625d95e5a5135b3f47ad7b093980198ce0e72e) therefore gives counts of switch classes of each r directly, and the histogram formula gives all labeled rank classes from that finer invariant.

Replay every labeled root-source representative in n=1,3,5,7 and each of its cuts: 32,835 classes, 2,098,185 boards. All histograms agree. At n7 the class counts by restriction rank r=3,4,5,6 are 240,5040,19040,8448. In a minimum-rank restriction r3 class, 15 of64 switches have rank4, the other49 rank5. For the Paley7 idempotent class this explains why ordinary rank is not switch-invariant even when the quadratic shore is fixed.

## Three distinct roots
- [Rank-four switching residue table](https://github.com/eliottcassidy2000/math/blob/9e776ff401f25b6ec1bc9d86b21da36b5ff17dd0/05-knowledge/results/riemann_tournament_rank_four_switching_residue_table_20261212.md): rank constraints are interpreted on a named switch orbit, not unrestricted adjacency.
- [Polygon triangulation switching rank](https://github.com/eliottcassidy2000/math/blob/9e776ff401f25b6ec1bc9d86b21da36b5ff17dd0/research/littlewood-tournament-switching-polygon-triangulation-rank.md): one common cut coordinate is read by local edge arrangements.
- [DRT quadratic adaptive switch reconstruction](https://github.com/eliottcassidy2000/math/blob/9e776ff401f25b6ec1bc9d86b21da36b5ff17dd0/05-knowledge/results/hadamard_drt_quadratic_adaptive_switch_reconstruction_20261212.md): Hadamard's switch-orbit reconstruction now has an exact rank-conditioned law.
This is a new labeled switch-class statistic alongside the conference-tetrahedron variance census, not the unlabeled A000568 count or a proof of Chan–Pak.
