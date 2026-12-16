# First induced squares on the Witt rail graph

**Exact in the finite conflict model.** This extends the [closed-form rail coloring](https://github.com/eliottcassidy2000/math/blob/276c1f1b7cc346bc22532cf58ba99aeac6c10a2e/research/rh-witt-rail-count-closed-form-and-direct-coloring.md) and [perfect-graph proof](https://github.com/eliottcassidy2000/math/blob/6e53db5d9e95566a7a1acb5593bec7a85eefe40d/research/rh-witt-carry-conflict-graph-perfect-and-exact-rails.md). It distinguishes optimal packing from a chordal or small-separator frontier; it does not address the global height theorem.

Vertices are the positive multiples of p through D, with an edge when i+j≤D and min(k,v_p(i))+min(k,v_p(j))>k. Put h=floor(k/2)+1 and M=p^h. High taps are the multiples of M; the others are low. For k=1 the graph is a threshold graph and has no induced square. For k≥2 the first D admitting an induced square is:

| Precision and prime | First D | High vertices in a witness | Low vertices |
|---|---:|---|---|
| even k, odd p | 2M+2M/p | M,2M | M/p,2M/p |
| even k, p=2 | 9M/2 | 2M,3M | M/2,3M/2 |
| odd k, odd p | 2pM+2M/p | pM,2pM | M/p,2M/p |
| odd k, p=2 | 5M | M,2M,4M | M/2 |

At the first three witnesses the square alternates high and low. In the last the cyclic order is M,2M,M/2,4M.

**Why these are first.** The high graph is the degree threshold graph; low vertices are independent. So an induced square either has two nonadjacent highs with two common low neighbors, or its three highs form an induced path. In the latter case the path center x is the least high (nested degree edges). The common low connects the two leaves but not x. Since the degree cap cannot exclude the least high, each leaf must have valuation strictly higher than x, hence be a multiple of pM. The larger leaf is therefore at least 2pM and D≥(2p+1)M.

For two highs x<y, let l be the greater of the two common lows. Then y+l≤D<x+y, so l<x. At even precision and odd p, if y≥3M then the claimed threshold is already exceeded. Otherwise the highs are M,2M and a low requires valuation at least h−1; the second low is at least 2M/p. For p=2 with x=M the second eligible low is at least 3M/2, forbidden by l<x. So x≥2M,y≥3M. In the minimal pair the high 3M has valuation h and forces l≥3M/2; taking y≥4M forces at most the same lower bound because p divides all low degrees and the only pair with y=4M and potentially smaller lows is (2M,4M). For that pair the least two lows are M/4 and M/2 if those are present (k≥4), so y+l≥9M/2. For k=2 the least allowed valuation is one and the bound only increases. For y≥5M it is immediate. This fills the potential gap at the high tap 4M.

At odd precision any high adjacent to a low is divisible by pM, so x≥pM,y≥2pM. For the minimal pair the second low is at least 2M/p (odd p) or 3M/2 (p=2). Any later y is ≥3pM. Compare those two-high thresholds with (2p+1)M: the three-high witness wins only for p=2 at odd k. Direct enumeration at the stated threshold minus one and at the threshold matched all 18 tested (p,k) pairs for p∈{2,3,5,7}, 2≤k≤6 and M≤600.

## Even deleting the canonical clique need not leave a small frontier

For k≥2 set t=max(1,k−h); then t≤floor(k/2). Use high taps divisible by pM in the interval (D/2+M,3D/4], and low taps with valuation exactly t in [1,D/4]. Their two sums meet the degree budget, the valuations sum to at least k+1, and both sides are independent. This is an induced complete bipartite graph of side sizes D/(4pM)+O(1) and (1−1/p)D/(4p^t)+O(1). It survives deleting the consecutive high clique used in the rail coloring (and deleting one possible low witness loses at most one vertex). For fixed p,k the remaining treewidth is still linear in D: the complete bipartite graph has minimum degree equal to its smaller side and treewidth at least that degree. The entire graph has a vertex cover of all high taps, so its treewidth is at most floor(D/M). This does not rule out arithmetic compression or constrain a separator using different physical coordinates; it rules out the idea that just removing the counted clique makes the named conflict graph low width.

The comparison to the [Sudoku separator](https://github.com/eliottcassidy2000/math/blob/32c2eb476541351f55404b50e60e895b71703734/research/sudoku-mod9-polynomial-shadow-and-exact-separator.md) is precise at the carrier level: small summaries require named incidence, not merely optimal coloring. In this graph the closed-form arithmetic yields optimal rails even though the residual dependence graph can have large width.
