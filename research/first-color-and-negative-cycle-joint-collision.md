# Nine is the first joint color / negative-cycle collision

For a tournament T, let I_T(x) count vertex-disjoint directed odd-cycle packings by number of cycles (cycles are counted up to rotation). Let F_q(T) be the sum over ordered q-color partitions of the product of the induced Hamilton-path counts, allowing empty colors. The joint register (all F_q, I_T(−2)) determines the whole packing polynomial on at most eight vertices, but not on nine, even for strong tournaments.

Use the packing expression from the [Grinberg–Stanley Rédei–Berge specialization](https://arxiv.org/abs/2307.05569):
```text
F_q(T) = Σ_P 2^|P| q^(n−Σ_C∈P (|C|−1)).
```
Indeed, apply the Hamilton-path packing formula inside each color. A named packing in the whole tournament can choose colors independently for its contracted cycles and for each remaining singleton. In particular F_1(T)=I_T(2). Since I_T(0)=1 and its degree is at most floor(n/3), the three scalar evaluations at 0,2,−2 already determine it for n≤8. At n≤11 the only possible remaining difference after these three reads is a multiple of x(x²−4). Any fourth evaluation outside {0,2,−2} then determines the whole polynomial.

## Strong sharp witnesses

List the out-neighbor masks in vertex order:
```text
A = [272,269,201,65,270,351,275,123,140]
B = [104,237,425,112,231,128,420,265,59]
```
They are strong by direct reachability. The rows below are indexed by half contraction d=Σ(|C|−1)/2; columns count the packings with 0,1,2,3 cycles.

| d | A | B |
|---:|---|---|
| 0 | (1,0,0,0) | (1,0,0,0) |
| 1 | (0,19,0,0) | (0,19,0,0) |
| 2 | (0,70,43,0) | (0,74,41,0) |
| 3 | (0,135,61,3) | (0,135,63,2) |
| 4 | (0,44,0,0) | (0,44,0,0) |

Thus F_q agrees at every q: q^9+38q^7+312q^5+538q^3+88q. Both I(−2)=−143. But I_A=1+268x+104x²+3x³, and I_B=1+272x+104x²+2x³. The difference is precisely x(x²−4). At d=2 the pentagon-versus-two-triangle trade is balanced in the color register; at d=3 the three-triangle-versus-triangle-and-pentagon trade supplies the cancellation in the negative register. This extends the peer's six-site separation of the individual observers, not by assuming either observer predicts the other.

The tables were verified by two algorithms: (1) enumerate directed simple cycles through their least vertex and recursively pack supports in increasing order of least vertex, and (2) for every odd support fix the least vertex first and permute the rest, multiply the support cycle counts over each unordered disjoint pair or triple of supports. Both give the displayed tables. Ascending spectators multiply F_q by q per new vertex and leave I_T unchanged, so joint collisions persist at every larger order without an additional strength claim.

Archive links: [S310's odd-cycle trade](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/05-knowledge/results/session310_positive_clocks_20261113/ODD_CYCLE_TRADE.md), [S197's canonical clone blocks](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/session197/converse-clone-lengths/PROOF.md), [the universal exterior register](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/research/tournament-module-exact-universal-weighted-path-cover-profile.md).
