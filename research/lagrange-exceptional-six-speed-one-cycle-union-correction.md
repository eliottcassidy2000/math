# A one-cycle correction to the six-speed tree certificate

For events A_i whose complement intersection is called safe, let G be a connected spanning graph with exactly one cycle, with cycle vertex set C. Then

    P(safe) ≥ 1 − Σ_i P(A_i) + Σ_{ij∈G}P(A_i∩A_j) − P(∩_{i∈C} A_i).

Indeed the Euler characteristic of the induced graph on the currently active events is the number of components minus one if the whole cycle is present, and otherwise the number of components. Adding the full-cycle indicator therefore bounds the union indicator pointwise, including the empty case. A triangle augmentation reads only one third intersection in addition to tree data. This is a certificate for each specified family, not a new uniform six-speed bound.

## Exact exceptional-set replay

Use the normalized six speeds (1,1/11,11/3,12,1/13,13) appearing at the weak end of the threshold-cut census. Their equivalent integer speeds in the same order are (429,39,1573,5148,33,5577). A_i={||v_i t||<1/14}. All endpoints lie on denominator D=14 lcm(v_i)=10,306,296. Exact endpoint arithmetic gives:

| Certificate | Resulting safe mass lower bound |
|---|---:|
| Best spanning tree | 3407/14196 |
| Best single added triangle (optimize graph jointly) | 306/1183 |
| Best connected one-cycle graph, any cycle length | 10177/39039 |
| Actual safe mass, all masks | 3863/10647 |

The best triangle graph uses edges 01,14,24,34,35,45; its cycle is 345. The unrestricted one-cycle graph uses 01,14,15,24,34,35 with cycle 1–4–3–5–1. Thus a single literal third-intersection correction already improves the local certificate, and the best one-cycle graph improves it further by reading a four-way intersection. Neither reaches the actual safe mass. The last number is specific to this board; it is not an estimate for other threshold-cut exceptions.

Replay: for each speed let h=D/(14v_i); toggle its bit at each endpoint kv_i^{-1}D±h mod D, k=0,…,v_i−1, initializing the wrap interval as active at 0. Group equal endpoints and add the distance to the next endpoint to the corresponding exact mask count b_M. Then P(∩_{i∈Q}A_i)=Σ_{M⊇Q}b_M/D. Enumerate all subsets of five or six of the fifteen possible graph edges, discarding disconnected graphs. For a connected six-edge graph the nonbridges form the one cycle; score using the formula above. For five edges omit the correction. The optimums and actual mass above are obtained by integer comparison.

Archive lenses: the [live-mass moment ledger](https://github.com/eliottcassidy2000/each-problem/commit/330d08ad522ffffff849f626a203280fab903f36) weights every active set the same at a given cardinality; the cycle correction instead singles out one named subset. [Clean-cut uncrossing](https://github.com/eliottcassidy2000/each-problem/commit/1aee3db69d7d9545fd9e517c4fd898cba948c351) separates genuine boundary contacts from spectators. The [seven-bin moment envelope](https://github.com/eliottcassidy2000/each-problem/commit/5532ae349fc8111a31f22835cce8ef08ae5beb7a) is an exact abstract envelope, unlike the fixed physical-event sweep used here. No GOOD intersection or unrestricted Lonely Runner conclusion follows.
