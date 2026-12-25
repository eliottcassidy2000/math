# The rate-one tournament quotient flip chain has a Gaussian cutoff profile

December 25, 2026. This resolves the gap between the transitive-start lower fence and the labelled upper fence in [Gauss transfer 896](https://github.com/eliottcassidy2000/each-problem/commit/6c6fde106515b4736dc6dbe648c5318668cd0191). Time is continuous, total flip rate one, and stationarity on ordinary classes is labelled-cube mass.

Let M=binom(n,2), t=M[(3/8)log n+s], and L=n binom(n−1,2). For a labelled founder T let a(T) be the average of S_ij S_ik over the L wedges with center i and unordered distinct leaves j,k, where S is its skew sign matrix. If a(T_n)→a, then
`TV → 2 Phi(|a| exp(-4s)/(2 sqrt(2))) - 1.`
In particular the worst-start profile is obtained by a transitive founder with a=1/3. This is a cutoff with window M.

## Likelihood and the uniform tail

Randomize the founder labelling first; this leaves its quotient law unchanged. Both the lifted law and uniform stationarity are constant on each isomorphism class, so the lift has exactly the quotient TV distance. Write rho=exp(-2t/M), w=rho². On the labelled cube, Fourier coefficients of the lifted likelihood are rho^e times the expected sign product of the corresponding support of e edges over founder relabellings. They have magnitude at most rho^e. A support with an isolated edge component contributes zero: swapping its two endpoints reverses the sign and fixes every other selected edge.

In the squared L² norm, total weight of connected supports on v≥3 sites is bounded by
`B_v = binom(n,v) v^(v-2) w^(v-1) (1+w)^binom(v,2).`
This chooses a spanning tree and permits all extra edges, an upper bound. For v≤n, use v!≥(v/e)^v and (1+w)^binom(v,2)≤exp(nwv/2); since nw→0, the bounds for v≥4 sum to O(n⁴w³)=o(1) at fixed s. Triangles on three sites also contribute O(n³w³)=o(1). Disjointness can only reduce the weight of component assemblies, so their weight is bounded by exp(sum B_v), and assemblies containing any nonwedge component have weight at most its total connected weight times this exponential. Hence the latter assemblies vanish in L². For exactly k wedge components the squared norm is bounded by (L w²)^k/k!, giving a uniformly summable tail in k.

## Fixed wedge families and the profile

Orient the two factors of each wedge outward from its center. For any fixed k pairwise vertex-disjoint wedges the expected founder product is a(T)^k+O_k(1/n), uniformly in T: the joint random images of their triples are independent uniform individual triples conditioned to be mutually disjoint, whose complement has probability O_k(1/n). Replacing their coefficient by a(T)^k therefore costs o(1) in L² for fixed k.

Under stationarity let G_n be the sum of the L wedge monomials divided by sqrt(L), and let U_(n,k) be the sum over unordered vertex-disjoint k-wedge families divided by L^(k/2). Then G_n tends in moments to G~N(0,1), and
`|| U_(n,k) - He_k(G_n)/k! ||_2 → 0`
for each fixed k, with He the probabilists' Hermite polynomials. Indeed, in a nonzero mixed product of r wedges every edge occurs at least twice, so the union has at most r edges. Each connected component contains at least two wedge occurrences, hence has at most r/2 components in total. The vertex count is therefore at most 3r/2; equality requires every component to be one wedge occurring twice. That yields Wick pairings, with pairings between distinct members of the disjoint family prohibited. In particular the mixed moments with powers of G_n converge to those of He_k(G)/k!, and the second moment of U_(n,k) tends to 1/k!. These identities prove the displayed L² approximation.

At time t, rho² sqrt(L)→exp(-4s)/sqrt(2). The fixed-k likelihood sum thus approaches the Hermite series with parameter theta=a exp(-4s)/sqrt(2). First truncate, use the fixed-degree approximations and moment convergence, then remove the truncation using the uniform L² tail above. Consequently the likelihood converges in distribution under stationarity to exp(theta G-theta²/2), and bounded second moments give uniform integrability of its distance from 1. Its half mean absolute distance from 1 is exactly the TV distance between N(theta,1) and N(0,1), namely 2 Phi(|theta|/2)-1.

Finally a(T)=(sum_i s_i²-n(n−1))/(2L). Its maximum is 1/3 (transitive score sequence, or equivalently zero cyclic triangles); its minimum is at least -1/(n−2). Any sequence of worst founders has a subsequence along which a(T) converges. The profile formula and monotonicity in |a| bound that subsequence by the transitive one. This proves the worst-start statement.

This is an independent-arc Markov chain on tournament classes, not the vertex-switch cube and not a statement about Hamilton count or number-theoretic dynamics.

## Non-lazy discrete time

The very same worst-start profile holds after floor(t) single-arc flips. A support of degree j has multiplier (1−2j/M)^floor(t). For j≤M/2 its squared absolute value is bounded by the continuous-time majorant with the rounded time, and for each fixed degree the ratio to the continuous multiplier tends to one.

For j>M/2 write k=M−j. Multiplying an invariant function by the product of all arc signs transforms it by the sign of the vertex relabelling and complements its supports. A degree-k support in this alternating sector must touch at least n−1 vertices, since otherwise an untouched transposition fixes the monomial but negates the function. Thus k≥floor(n/2). The entire high-degree squared norm is at most
`sum_{k >= floor(n/2)} binom(M,k) exp(-4 floor(t) k/M) = o(1),`
because M exp(-4 floor(t)/M)=O(sqrt(n)) in the profile window. For example, bound the first majorant term by (e M w/k)^k and the subsequent ratio by O(n^(-1/2)). The positive low degrees then give precisely the same likelihood limit. Although the labelled non-lazy chain has a parity obstruction, it does not survive the quotient at this scale.
