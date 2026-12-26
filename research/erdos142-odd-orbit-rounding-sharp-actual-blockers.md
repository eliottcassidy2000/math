# Erdős 142: actual blocker boards asymptotically attain the odd-orbit rounding tariff

Companion to [odd doubling orbit tariff](https://github.com/eliottcassidy2000/each-problem/commit/0d32f154304dfd969858413bd9af39a2747db512). **PROVED sharpness on actual sparse 3-AP-free boards**, not on near-extremizers. For each odd doubling orbit of length r>=3, the one-fiber charge cannot be reduced by a constant factor uniformly over all actual blocker boards. Physical edge order matters, so the graph cannot contain a literal r-cycle using these r lanes, but it approaches the same weighted integrality gap.

## Realizing a finite order-compatible graph

Fix m odd and batch residue x mod m. Choose an ordered finite vertex list 1,...,s with desired lane residues u_i mod m, and any simple graph G whose edge i<j satisfies u_i=2u_j mod m. Choose positive integer deficits d_1>2d_2>...>2d_s>0, with d_i≡u_i mod m. Choose N≡x mod m greater than all d_i; put
    A={N-d_i:1<=i<=s}, B={N+d_i-2d_j: ij in G, i<j}.
Then A⊂[0,N), B⊂[N,infty), and B⊂x+mZ. Select deficits in the open cone above, avoiding finitely many proper rational hyperplanes as follows:
* A is 3-AP-free by avoidance of all 2d_j=d_i+d_k with distinct indices.
* B edge forms f_ij=d_i−2d_j are distinct linear forms. Avoid equalities of distinct forms and all 2f_ij=f_ab+f_cd for three distinct edges. The latter cannot be a formal identity: the coefficient −4 at target j would require both right-hand target indices j (each contributes at least −2), whereupon the remaining source coordinates force all sources equal.
* No forced old removal from two new points: for distinct B forms f,g, equality 2(N+f)−(N+g)=N−d_i means 2f−g=−d_i. This is never a formal identity since at the target of f the coefficient is −4 minus a coefficient of g, at most −2.
* No extra old-pair blockers: all expressions d_i−2d_j with i<j are pairwise distinct as forms; avoid their equalities unless the unordered pair is identical.

An open cone in R^s has integer points in every prescribed residue lattice coset outside a finite union of proper hyperplanes: take a rational point in the cone off the hyperplanes, scale to large size and round each coordinate in its residue class; all strictly nonzero linear forms remain nonzero. Hence these conditions can all be met simultaneously. The blocker graph is exactly G, with the same half-LP and integer optimum, no prior forced removal. N can then be increased in its residue class until the old sites are nonnegative. This argument does not guarantee compact board height or high density.

## Odd lane family attaining the tariff

Let u_i cycle through one odd orbit of length r>=3 under division by 2. Choose k even and order rk vertices by k rounds, each round listing colors 0,1,...,r−1. Add every edge i<j for which the color of j equals the color of i plus 1 modulo r. These edges satisfy the needed lane congruence.

The consecutive vertices of the full list are edges, so pairing successive vertices gives a perfect matching. Thus the fractional cover cost is exactly rk/2 (all-half solution is optimal).

In an independent set, if two successive colors both occur, every chosen vertex of the earlier color in cyclic order must be physically LATER than every chosen vertex of the next color (else an edge is present). All r colors cannot occur: these inequalities give a strict cyclic ordering contradiction. Delete one absent color and pair the remaining r−1 colors into adjacent pairs. In any such pair, the two counts sum to at most k+1: if the first chosen vertex of the first color is in round t, selected first-color vertices are confined to rounds t,...,k and selected next-color vertices to rounds 1,...,t (or fewer). If one color is absent the same bound is automatic. Therefore
    (r−1)k/2 <= alpha(G) <= (r−1)(k+1)/2.
The lower bound comes from selecting k vertices in each of (r−1)/2 independent colors. Consequently
    k/2−(r−1)/2 <= tau−tau* <= k/2.
The odd-orbit rounding bound is exactly k/2 for the all-half optimal LP (each fiber has k sites). For fixed r and k→infty, the ratio tends to 1. Realize G by the previous construction. The orbit-length-one lane also has exact limiting sharpness using a complete graph on an even number of vertices, realized by the same generic construction.

This separates sharpness in the actual blocker class from sharpness on good comparison shells. Boards here can be extremely sparse; they do not establish that a near-extremizer has a large LP gap, or that a cheap right batch exists. Neither Erdős 142 nor the signed mean is solved.

The archive's [thin dyadic-core decoder](https://github.com/eliottcassidy2000/math/commit/b963a6c9339503c252de3b26661b22330b27de5c) retains the named graph rather than the quotient; the [two-portal named spectral alias](https://github.com/eliottcassidy2000/math/commit/07f5b61fb68bb0393bb3c2150bf66a3445ec125a) shows why pair shadows can lose actual interior membership. Here the lane quotient is kept fixed while physical order permits asymptotically the full fractional obstruction. The [near-dilates archive](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L15213-L15219) marks the remaining density restriction.
