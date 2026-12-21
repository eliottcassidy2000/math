# The near-extremal Gilbreath apex has stability base exactly two

Starting from the [two-endpoint rigidity and signed-path bound](https://github.com/eliottcassidy2000/abstract-structures/blob/c95cf941dccf7b24ab4cc2dee0232f0e7c485ff8/abstract-concepts/gilbreath-extremal-apex-two-endpoint-rigidity.md), keep the position of the larger child at every row. This is a moving marked seam, as in the [Zeckendorf–Ferrers fork](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/05-knowledge/results/squaresum_ferrers_routed_zeckendorf_fork_20261209.md), not a census of signs in the full Pascal triangle.

Let the aperture be [0,M], let the depth-t apex be M−δ, and define C_t as the best uniform coefficient in max dist(x_i,{0,M}) <= C_t δ. For t>=1,
```
binom(t−1, floor((t−1)/2)) <= C_t <= 2^t .
```
In particular C_t^(1/t) tends to 2. This replaces the previous superexponential upper bound by the correct exponential base; it does not identify the exact finite-depth constant.

## Upper bound: invert only along a marked seam

Write z_{r,i} for row r, indexed by 0<=i<=m=t−r, and e_{r,i}=dist(z_{r,i}, M Z). Every entry stays in [0,M], so this is distance to the two endpoints. From |u−v|=w, the quotient group triangle inequality gives e(u)<=e(v)+e(w) and e(v)<=e(u)+e(w). Thus one can move horizontally in row r at cost the error of the corresponding site of row r+1.

Starting with h_t=0, choose the larger child of z_{r+1,h_{r+1}} at every step backward. Then h_r is either h_{r+1} or h_{r+1}+1. The selected entries can only grow as we move toward the inputs, since each parent is the absolute difference of two nonnegative children. Hence all the marked e_{r,h_r} are <=δ.

For i>=h_r, induction down rows proves e_{r,i}<=δ 2^i: take the walk from h_r to i, paying upper-row sites u=h_r,...,i−1. These satisfy u>=h_{r+1}, so their costs are at most δ 2^u. The marked start costs at most δ, and 1+sum_{u=h_r}^{i−1}2^u <=2^i. Reflecting every row proves e_{r,i}<=δ 2^(m−i) for i<=h_r. In particular every input has error <=δ 2^t. The selected side matters; no independence of signs is used.

## Lower bound: one hot endpoint and a nonnegative Newton tail

Choose k=floor((t−1)/2) and set the tape to
```
(M, ε binom(0,k), ε binom(1,k), ..., ε binom(t−1,k)).
```
Take ε sufficiently small that all tail entries are below M/3. The tail's higher absolute differences are ordinary forward differences, since all its Newton coefficients are nonnegative. Specifically the first tail entry at depth r is ε when r=k and zero otherwise, by Pascal's identity (after r>k the row is zero). The high left boundary therefore stays M until it loses ε at precisely that depth, and the apex is M−ε. Yet the last raw entry is ε binom(t−1,k), with exactly that endpoint distance. This gives the lower bound including t=1.

The upper bound is for arbitrary tapes, and the lower witnesses are synthetic. Nothing here proves that consecutive prime gaps nearly saturate the range or rules out a leading-wall defect. A concrete next goal is to exploit prime constraints along the marked seam rather than in all t+1 marginal positions.
