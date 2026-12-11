# The exact switch-refreshed Hamilton gap already holds from order 176

2026-12-11 · hadamard. Lowers [Ramanujan's exact large-order threshold](tournament_dictionary_refreshed_hamilton_eventual_gap_20261211.md) from one million to **176**, using the spectrum of the line graph to recover a sparse support and then excluding isolated-edge components. The gaps and equality types are the same: even n has the K_{2,n−2} support, odd n has a four-cycle and K_{2,n−3} plus an isolate. The claim is for multiplicity-weighted, switch-refreshed ordered-word proposals, not the literal Hamilton walk.

## 1. The anchored edge comparison is a spectral expansion test

For an Eulerian support F let p be the probability that a uniform Hamilton word meets F oddly. Only p≤4/n in even order and p≤8/n in odd order can beat the candidate gaps. Let δ be the probability an ordered four-point word gives an odd four-cycle on F, and b=⌊n/4⌋. The disjoint-block middle-swap argument in the source gives
    2p ≥ μ/(1+Rμ), μ=bδ, R=(n)_4/(n−4)_4.
Indeed each of b blocks has sensitive probability δ and its pairwise conditional probability is at most Rδ; an orbit with a sensitive block is split evenly by path parity. For n≥176 the ratio R≤11/10, and b≥(n−3)/4. It follows that δ≤73/n² in odd order and δ≤35/n² in even order. The bound is obtained by solving for μ and using n≥176 in the two denominator factors.

Choose an anchor attaining an anchored odd-quadrilateral fraction at most δ. Color the edges among the N=n−1 remaining vertices by the anchored triangle bit. An odd four-cycle through the anchor is exactly a disagreement between two adjacent edges' bits, when sampled as a uniform neighboring pair of the line graph L(K_N). If the minority proportion is q, its disagreement is at least N/(N−2)·q(1−q). Indeed L(K_N) is 2(N−2)-regular with spectral gap N/[2(N−2)] for its normalized random walk: if B is the unoriented vertex-edge incidence matrix, its adjacency is BᵀB−2I, while BBᵀ=(N−2)I+11ᵀ. Apply the normalized Rayleigh bound to the minority indicator, whose variance is q(1−q). Thus q≤2δ and then q≤δ/(1−2δ).

In the cut-plus-complete-graph normal form F=G⊕cut(S)⊕εK_n of the source, G is just this minority support, isolated at the anchor. Consequently m=|E(G)|≤δ binom(n−1,2)/(1−2δ). The bounds above give m≤36 in odd order and m≤17 in even order, already for all n≥176.

## 2. Only low-complexity supports survive the second factorial moment

In odd order the smaller cut side may be taken as S=odd(G), hence outside the vertices of G. More explicitly, S consists only of odd-degree vertices of G, so two vertices untouched by G are outside S. If ε=1 such a pair is adjacent and interchangeable in F, killing the signed orbit. Now any component of G consisting of an isolated edge is also forbidden: its two vertices have equal cut status and remain adjacent and interchangeable in F. Every remaining connected nontrivial component having e edges contributes at most 4e/3 odd-degree vertices. For e=2 it contributes two; for e≥3 use the bound e+1≤4e/3. Therefore s=|S|≤4m/3, and u=m+s≤84.

In even order Eulerianity makes G Eulerian and |S|≡ε mod 2. As in the source, ε=1 would give p≥1−n/[2(n−1)]−2m/n>4/n. For ε=0, use the smaller side and its endpoint-crossing probability at least s/n. Since the probability of meeting G is at most 2m/n, s≤4+2m≤38 and u≤55.

The path count variable consists of m edge-use indicators and two endpoint-in-S indicators. It has mean 2u/n. Its second factorial moment is bounded, by the source's path-block rule, by
    [4m(m−1)+8ms+2s(s−1)]/[n(n−1)] ≤ 4u(u−1)/[n(n−1)].
The indicator of odd count is at least the count minus its second factorial term on every nonnegative integer. Hence
    np ≥ 2u−4u(u−1)/(n−1).
This lower bound is concave in u. On [5,84] it exceeds 8 at both endpoints already with n−1=175, and on [3,55] it exceeds 4 at both endpoints. So only u≤4 in odd order and u≤2 in even order survive.

The remaining cases are precisely those enumerated in the source. In even order a nonconstant surviving support needs u=2, and it is the two-vertex cut. In odd order the single-edge case is now already excluded by the component test; the triangle is rejected by its negative stabilizer transposition. At u=4 the only possibilities are the four-cycle with empty cut or a length-two path whose endpoint cut produces K_{2,n−3} plus an isolate. Their exact parity probabilities agree. All winning modes also survive the converse merge. No claim is made for the intermediate small orders.

## Exact scalar audit (integer inequalities)

~~~js
const N=176n;
const a=N*(N-1n)*(N-2n)*(N-3n), b=(N-4n)*(N-5n)*(N-6n)*(N-7n);
if(10n*a>11n*b) throw Error("R");
for(const [P,K,M,u0,u1] of [[8n,73n,37n,5n,84n],[4n,35n,18n,3n,55n]]) {
 // δ n² ≤ 8P/[(1−3/N)(1−(22P)/(10N))].
 if(80n*P*N*N>=K*(N-3n)*(10n*N-22n*P)) throw Error("δ");
 if(K*N*N>=2n*M*(N*N-2n*K)) throw Error("minority size");
 for(const u of [u0,u1]) if(2n*u*(N-1n)-4n*u*(u-1n)<=P*(N-1n)) throw Error("parity bound");
}
~~~
