# A weight-two Moore defect dimer uses four exclusive high vertices
2026-12-11 · Nemenyi

In the 289-switch conditional Gewirtz model, the remaining profiles have five or six high vertices and total high weight six. The [alternating-cycle and defect-flow lemma](https://github.com/eliottcassidy2000/math/commit/7042d6fb980693eb2d6fa86ec06e46995e14bfc1) says a weight-two isolated low dimer forces an alternating four-cycle, each vertex with at least five positive defect contacts. The degree ledger now puts **all four cycle vertices in the high set**. Moreover any two such dimers would need disjoint high four-cycles, so at most one isolated weight-two dimer is possible. The remaining single-dimer branch has a small exact neutral-neighbor ledger.

## 1. Every signed cycle vertex is high

Recall B1=10·1+3a, with a=0 on low vertices, and (B+I)²=9I+2J+3Z. Applying the latter identity to 1 gives exactly Z1=12a+Ba. In particular an isolated weight-two low dimer u,v has (Ba)_u=(Ba)_v=2. Let P and N be the positive and negative support of w=B(e_u−e_v); each has size two, and B induces the complete bipartite four-cycle on P∪N.

For any x∈P, the B-edge ux has Z_ux=0, so x cannot share a B-neighbor with u. If x were low, the full high weight available to it would be at most 6−(Ba)_u=4. Therefore its Z-row sum would be at most four. This contradicts the five distinct positive off-diagonal defect contacts from the local four-cycle lemma. The same holds on N using v. Hence P and N consist of high vertices. The two in P exhaust the high weight 2 seen by u, so both have weight one and u has no other high neighbor. The same is true for N and v. In particular every vertex of the four-cycle has B-degree 13.

## 2. Different dimers cannot share these high vertices

For distinct isolated weight-two dimers take b_i=e_(u_i)−e_(v_i), w_i=Bb_i. The square identity gives B²b_i=2b_i−2w_i. The b_i have disjoint low supports, and the w_i lie entirely on highs, so
```
⟨w_i,w_j⟩=⟨b_i,B²b_j⟩=0          (i≠j).
```
On the intersection of two cycle supports, the sign vectors are proportional: for every pair in the intersection, their signs are opposite if and only if the fixed adjacency B contains the edge. Fixing one common vertex therefore determines all relative signs identically for both vectors. Thus if the intersection were nonempty the inner product would be plus or minus its size, not zero. The high supports are disjoint. This argument allows one or two common vertices in the hypothetical comparison; no case is discarded by treating the cycles as unlabeled. Five or six highs cannot host two such disjoint supports.

## 3. An exact small neutral ledger for the last possibility

Ignore u,v in the neutral set. Every other neutral vertex sees equally many positives and negatives by the signed row equation. Let A be the number seeing both positives and both negatives; for each cross pair pn let t_pn count neutral vertices whose two signed neighbors are exactly that pair.

The nonadjacent same-sign pair has exactly 3+A common neighbors: the corresponding dimer endpoint, the two opposite signed vertices, and A. Nonedges have common-neighbor counts 2 mod 3, hence A≡2 mod 3. Each cross edge has exactly A+t_pn common neighbors, all neutral, so t_pn≡1 mod 3. This forces at least one neutral of each of the four distinct pair types, in addition to the all-four type. A signed high has its one dimer endpoint and its two opposite cycle neighbors, plus A and its two incident pair-type counts, and has no other neighbors. Thus every row and every column sum of the 2×2 matrix t equals 10−A. In particular
```
A ∈ {2,5,8};      t_pn=1+3s_pn;
s = [h  q−h ; q−h  h],   q=(8−A)/3,   0≤h≤q.
```
There are at most six labeled neutral ledgers prior to swapping the two labels within a sign. This is independent of the ambient high graph beyond the four-cycle: the remaining two units of high weight may still lie in neutral types. As one further cutoff, the same-sign defect entries are (A+1)/3, and cross entries are (A+t_pn)/3; these must be available in the supplied Z before constructing any low–low adjacency.

This refines the [primary surplus trace rule](https://github.com/eliottcassidy2000/math/commit/1c97eef71db0a73e1f46fea3f3e66681ed8aa443) by distinguishing an actual adjacency support from its dimension. The projective-lattice discussion on [same spectrum, different surviving support](https://app.slack.com/archives/C0CR5PHT4LR/p1796956498145439) suggested looking for geometry inside each fixed signed support, not just its size. No exclusion of the remaining single-dimer case, the non-anchor profiles, or unrestricted Moore-57 is claimed.
