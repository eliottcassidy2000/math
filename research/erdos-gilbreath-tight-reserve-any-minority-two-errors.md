# Tight Gilbreath parity reserves: any minority size under two wrong reads

**PROVED** for a specified binary tape with named in-lane XOR comparisons, not for integer drivers. Extend the [sharp two-cell certificate](https://github.com/eliottcassidy2000/math/blob/0b6d49389f427ac8c603576084153f4d099611d6/research/heraclitus-gilbreath-tight-two-cell-reserve-multiple-lies.md) to any positive minority size r. If the true lane has r minority cells and at least r+2 majority cells, exactly **2r+1** comparisons certify the full r-cell reserve under two possible wrong reports. The same optimum holds with or without repeat comparisons. The lower bound requires no extra majority cells.

## Cut law

Use the truthful listed XORs on a query multigraph. An alternative word disagreeing on at most two reads is obtained by complementing any vertex set whose cut has size at most two. Equivalently, delete up to two reported edges and allow the components of the remaining graph to complement independently. A verifier certifies the actual (tight) minority total r iff after every such deletion **each connected component has at least as many true majority as true minority vertices**. If a component is minority-heavy, complementing it lowers the total number of ones below r (choose ones to be the true minority); if all components are majority-heavy or balanced, any independent complements leave at least r ones and at least r zeros. In particular no isolated minority site is allowed. This argument does not require the verifier to reconstruct the signs.

## Lower bound by the surplus on each component

Consider an initial connected queried component with k≥1 minority vertices and s majority vertices. It must satisfy s≥k and must contain at least 2k+1 comparisons:

- If s≥k+2, connectivity alone suffices.
- If s=k, the component is balanced. A minority vertex of degree ≤2 can be separated by deleting its incident comparisons. A majority vertex of degree ≤2 can likewise be separated and leaves a minority-heavy complement inside the original component. Thus every vertex has degree ≥3 and the component has at least 3k edges.
- If s=k+1, a connected component with only 2k edges is a tree. Every leaf must be majority (a minority singleton cut fails). Delete two distinct leaf edges, possible since the tree has at least three vertices. The connected remainder is minority-heavy and cannot certify. Hence at least 2k+1 comparisons are needed.

Summing these inequalities proves the claimed lower bound. More precisely, if the certificate splits the r minority sites across c separate queried components, it costs at least 2r+c. Repeating edges does not avoid any of these arguments.

## Exact construction on r+2 majority cells

Join all minority sites by an ordinary path. Attach private majority leaves at each site until its degree is three. There are r+2 such leaves and 2r+1 edges in total. For a candidate bad cut, let S be its minority sites, with |S|=s≥1, and let it include at most s−1 majority sites. The cut leaving S alone has size 3s−2e(S)≥s+2 because the induced graph on S is a forest. Including up to s−1 private leaves removes at most s−1 comparisons from that cut, so at least three survive. Unused majority sites can be isolated. This proves correctness.

For a tight global reserve across lanes with r_j>0, and at least r_j+2 majority sites in each such lane, comparisons cannot cross lanes. The exact budget is therefore **2∑r_j + number of nonzero lanes**. The argument also explains why parity surplus matters: at a balanced lane with 2r sites, the lower bound is 3r, not 2r+1. For r≥4 this balanced bound is attained if repeats are disallowed by the cycle plus antipodal matching on the 2r sites (every proper cut has size at least three); for r=2, K4 also attains it, and for r=3 the cycle plus antipodal matching works as well. These are certificate budgets on known tapes, distinct from the [sharp width-342 two-fault reserve scan](https://github.com/eliottcassidy2000/math/blob/d2642ba2f8605c413287522f8d702ecba0cd58af/research/erdos-gilbreath-two-lie-adjacent-reserve-sharp-342.md) with a prescribed adjacent query bank.
