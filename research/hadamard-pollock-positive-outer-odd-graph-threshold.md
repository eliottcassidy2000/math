# Positive outer-shell cuts in the Gaussian prime-choice graph

Combine the [outer odd graph](https://github.com/eliottcassidy2000/math/blob/e56b75fb81adebc44c697f450a956b78c056f76b/research/riemann-pollock-folded-shell-odd-graphs-moore-transition.md) with [Hardy's Gaussian shell](https://github.com/eliottcassidy2000/math/blob/1aeb2f08e75eb385049faac779a56c5c8d85f53c/research/hardy-pollock-square-shell-folded-cube-positive-connectivity.md). We study paths constrained to the *outer* slice, not paths free to use other layers of the folded cube.

For a squarefree product N of 2r+1 distinct split primes, choose one Gaussian factor of each and let its argument be θ_i. An outer vertex is an r-set S, with the Gaussian factors at S conjugated. Its argument before folding is A−2Σ_{i∈S}θ_i, where A=Σθ_i. Single-prime turns, after identifying complementary orientations, give adjacency exactly when the outer labels are disjoint.

Assume all these displayed arguments lie in (0,π/4). The positive equal-center packets (m±u,m±v) with u+iv the chosen product have max(u,v)=u=√N cos(A−2Σθ_i), so requiring m±u and m±v≥2 selects a downward-closed threshold family Σθ_i≤T. The no-wrap assumption is important: across an axis or a diagonal the cut need not be monotone.

## Bound on components containing a move

Order the 2r+1 weights increasingly. Every edge in the selected graph divides 2r labels into two disjoint r-sets, leaving one vacancy h. If h is not the largest label, replace the largest label by h in the endpoint containing it. The altered endpoint is still selected, stays disjoint from the other endpoint, and the new edge shares that other endpoint. Thus every component containing an edge contains a partition of the first 2r labels. There are at most (1/2) binom(2r,r) such components. This bound is sharp for threshold families: keep every r-set of the first 2r and none involving the last label, leaving precisely a matching. It does not count isolated vertices.

For Petersen (r=2), any selection of seven or more vertices in this monotone regime is connected. Sorting the labels makes the family an ideal in the coordinatewise order on ordered pairs. The only ideals of size seven are

    12 13 14 15 23 24 25
    12 13 14 15 23 24 34.

Both can be checked for connectivity by disjointness. Any larger ideal contains a seven-vertex ideal, and every extra vertex has at least one neighbor in that set because Petersen is cubic and only three vertices are outside it (one being the vertex in question).

## Exact positive shell attaining three separated edges

Take the five Gaussian factors (10+i),(41+4i),(46+5i),(52+5i),(13+2i), of distinct prime norms 101,1697,2141,2729,173. Their product norm is 173248515578309. For m=13100002 the three Petersen edges that survive are

    12—34, 13—24, 14—23.

For replay, the real parts for 12,13,14,23,24,34 are respectively 12994570,13037578,12988678,13028690,12978230,13023422. The four real parts for 15,25,35,45 are 13146550,13143278,13155710,13141250. All ten imaginary parts are positive and smaller than the corresponding real part (direct integer multiplication). Thus the cutoff u≤m−2 selects exactly the six pairs of the first four labels. Every surviving packet is positive and primitive. This is a statement about required intermediate moves inside the outer slice, not an obstruction to connecting packets through the inside of the folded cube or to satisfying a specified Pollock target.
