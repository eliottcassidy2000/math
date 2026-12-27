# The bounded-one named score fiber has exp(Theta(n^(3/2))) transports

2026-12-27. This answers the [fixed-score matching witness](https://github.com/eliottcassidy2000/math/commit/f22d9233a8f600fef65b572d06c12105e72f2f41) question about the full uniform orientation fiber. The matching subfamily, while attaining the extremal Hamilton constant, is exponentially rare at a much larger entropy scale in the full score fiber. We also obtain the sharp asymptotic maximum number of reversed arcs from the full cut profile.

## The exact carrier

Use the previous even-order named score, with n=2m+2 and the extreme reversal n->1 pinned. Since vertex 1's prescribed ledger divergence is +1 and it has no incoming ledger arc, the pinned arc consumes all its outward ledger flow; similarly the final sink n has no other incoming reversed arc. Thus the interior N=2m labels carry precisely a binary acyclic transport with ledger arcs i<j, each of the first m vertices divergence +1, each of the last m divergence -1. Reverse the ledger arcs in the original transitive tournament. All resulting tournaments are strong because 1->every interior vertex->n->1. Every named score is fixed, every sorted score deviates from its transitive counterpart by <=1. There is no sampling assumption.

Every ledger cut after k interior vertices has exactly

    q_k = min(k,N-k)

crossing edges (sum the divergences in that prefix). In particular the backward span S=sum q_k=m²=N²/4 is exact throughout the interior fiber. The number R of ledger arcs is NOT fixed. Acyclic flow decomposes into m edge-disjoint increasing source-to-sink unit paths, with multiplicity product_v max(in_v,out_v)! if one chooses all pairings of incoming/outgoing contacts and source/sink ends; this follows by pairing at each vertex and following increasing paths. The minimal R=m case has a direct matching between sources and sinks, exactly m! orientations. Those are the extremal Hamilton witnesses of the earlier construction, not the full orientation measure.

## The fiber has exponential entropy at scale N^(3/2)

Let F_m be the number of distinct binary transports. Then

    (log 2/(8 sqrt(2)) - o(1)) N^(3/2) <= log F_m
        <= (pi/(2 sqrt(3))) N^(3/2).

All logarithms natural. In particular F_m=exp(Theta(N^(3/2))), so the matching proportion m!/F_m is exp(-Theta(N^(3/2))).

For the upper bound, every allowable arc of span h has independent formal weight exp(-lambda h); this is a counting partition function, NOT an independent arc model for the constrained fiber. Since all transports have the same S,

    F_m <= exp(lambda S) product_{h=1}^{N-1}(1+exp(-lambda h))^(N-h).

Use sum_{h>=1} log(1+exp(-lambda h)) <= (1/lambda) integral_0^infty log(1+exp(-t))dt=pi²/(12lambda), by monotonicity and the alternating convergent series. Choosing lambda=pi/(sqrt(3N)) yields the upper constant. This is the span tilt from the Hamilton bound applied to the orientation count itself.

For the lower bound choose b=largest even integer <=sqrt(m), and use b² central sources and b² central sinks; connect all remaining sources to sinks via a fixed arbitrary matching avoiding core vertices. The core consists of 2b consecutive blocks of b vertices. Across interface j between successive blocks place any b×b binary matrix with every row and column sum d_j=min(j,2b-j), j=1,...,2b-1. Then at every vertex the outgoing ledger degree minus incoming degree equals +1 in first b blocks, -1 in last b. All other core arcs absent. Thus every such independent block bank is a distinct actual orientation in the exact score fiber.

For a degree k in 0..b, split row and column labels into b/2 pairs. Arrange the pair cells on cyclic diagonals. Use t=min(k,b-k) diagonals of 2×2 permutation cells (two independent choices per cell), u=(k-t)/2 diagonals of full cells, and leave the rest zero. Both integer and t+u<=b/2 since b is even. Every row and column then sums to t+2u=k. This gives at least 2^((b/2)min(k,b-k)) matrices. Across the increasing and decreasing interface degrees multiply the independent choices, giving

    exponent of 2 >= (b/2) * 2 * sum_{k=1}^{b-1} min(k,b-k)
                  = b³/4.

As b/sqrt(m)->1, this proves the lower constant. All choices are literal binary arc choices; no factorially overcounted path decomposition enters.

## Typical number of reversals under the uniform orientation fiber

Deterministically R<=O(N^(3/2)) by splitting arc spans at sqrt N (or the sharp bound below). Conversely, with probability 1-exp(-Omega(N^(3/2))) in the uniform F_m fiber, R>.001 N^(3/2) for sufficiently large m.

To see this, let 0<eps<1 and weight every possible backward arc by z exp(-lambda h), z=eps², lambda=2eps/sqrt N. Count sets with S=m² and R<=eps N^(3/2). Each has weight >=z^(eps N^(3/2)) exp(-lambda S). The log of the unconstrained product is <=z N/(exp(lambda)-1)<=eps N^(3/2)/2. The correcting span term lambda S=eps N^(3/2)/2. Thus their total count <=exp[(eps+2eps log(1/eps)) N^(3/2)]. For eps=.001 this coefficient is <.015, whereas the proved F_m lower coefficient is >.061 asymptotically. Division establishes the claimed rarity (for example exponent gap .04 for all sufficiently large m). No orientation independence after conditioning.

So the uniform pinned fiber has R=Theta_P(N^(3/2)), average backward span S/R=Theta_P(sqrt N). The selected matching skeleton has R=m and average span m; it is not representative of this physical measure. This does NOT imply a Hamilton-count upper or lower for a typical flow beyond the span-wide upper already proved: the count and its optimization remain distinct.

## Sharp maximum number of reversals

In fact max_{fiber} R = (2/3+o(1)) N^(3/2) = (4 sqrt(2)/3+o(1)) m^(3/2).

Upper: partition the line of N labels into consecutive blocks of length ell=ceil(N^(3/4)) with a uniformly shifted origin modulo ell. A given arc of span h crosses a block boundary with probability <=h/ell, so choose a shift with at most S/ell=o(N^(3/2)) interblock arcs. For an actual block of l<=ell vertices, internal span S_B is at most its sum of the original cut counts, hence <=l max_{k in block} q_k. If it has R_B internal arcs, there are at most l arcs of each positive length, so even the cheapest allocation of lengths satisfies S_B>= R_B²/(2l) (fill each length capacity l successively). Therefore R_B<=l sqrt(2 max q_k). Sum over the blocks and add the o term. The Riemann upper sum converges because q_k/N=min(k/N,1-k/N) is continuous. Its integral is

    integral_0^1 sqrt(2 min(t,1-t))dt = 2/3.

This bound uses the actual entire cut profile, a stronger observer than its total S.

Lower: take m0=T_k=k(k+1)/2<=m maximal triangular. Use m0 central sources followed by m0 central sinks; reconnect any remaining source/sink labels by a fixed matching. In the source half, for each i with T_(s-1)<i<=T_s give it edges to its next s vertices, initially only counting those ending in its own half. If temporarily allowed to run across the middle, each source has exactly s-1 incoming arcs: the s-1 incidences are r-1 from its own group and s-r from the preceding group for i=T_(s-1)+r, 1<=r<=s; no earlier group reaches it. Thus the full forward-nearest prescription has source divergence+1 and its outdegree sequence is 1 once,2 twice,...,k k times. Mirror this within the sink half by reversing order and arc directions in the ledger (still increasing, now divergence -1). The remaining outgoing cross demands at the last k sources are 1,2,...,k and the reflected incoming cross demands are k,...,2,1. A Ferrers matrix realizes both: row r uses the first r columns of a k×k sheet. Exactly m0 crossing arcs fill the demands, no duplicates. The resulting actual transport has

    R_core=2 sum_{s=1}^k s² - m0 = (4 sqrt(2)/3+o(1)) m0^(3/2).

The added matching's O(sqrt m) arcs do not affect the leading term; m0/m->1. Thus lower matches upper. On triangular m the construction even reproduces the finite greedy nearest-edge outdegree pattern, but no assertion of exact finite optimality for every nontriangular m is needed.

## Exact census through nine pairs

A direct row-by-row recurrence stores the current incoming degrees of the unprocessed labels. At the next vertex choose exactly incoming+1 later targets if a source, incoming-1 if a sink; if impossible reject. Each row uniquely specifies its ledger arcs and weight z^outdegree. Memoization gives the exact coefficient histogram of R, not marked path-bank multiplicities.

|m|F_m|min R|max R|m! coefficient|mean R (rounded)|
|---:|---:|---:|---:|---:|---:|
|1|1|1|1|1|1|
|2|4|2|3|2|2.500|
|3|48|3|7|6|4.542|
|4|1440|4|11|24|6.999|
|5|96464|5|16|120|9.815|
|6|13350112|6|22|720|12.957|
|7|3601985728|7|28|5040|16.399|
|8|1810415207680|8|34|40320|20.120|
|9|1633521303850624|9|42|362880|24.103|

The minimum coefficient is exactly m! in each case, as required. The maximum agrees with the greedy nearest-successor construction through m=9; this is a finite check, not a proof of the greedy rule's exact finite optimality.

Replay:
```js
function census(m){const N=2*m,M=new Map();function rec(i,arr){if(i===N)return [1n];let key=i+":"+arr.join(",");if(M.has(key))return M.get(key);let d=arr[0]+(i<m?1:-1),l=N-i-1;if(d<0||d>l)return [];let out=[];function choose(a,j,left){if(!left){let z=arr.slice(1);for(let k of a)z[k]++;let r=rec(i+1,z);for(let k=0;k<r.length;k++)if(r[k])out[k+d]=(out[k+d]??0n)+r[k];return}for(let k=j;k<=l-left;k++)choose([...a,k],k+1,left-1)}choose([],0,d);M.set(key,out);return out}let z=rec(0,Array(N).fill(0)),total=z.reduce((a,b)=>a+b,0n),meanNum=z.reduce((a,b,i)=>a+b*BigInt(i),0n);return{m,states:M.size,total:String(total),min:z.findIndex(x=>x>0n),max:z.length-1,matching:String(z[m]),mean:Number(meanNum)/Number(total),hist:Array.from({length:z.length},(_,i)=>String(z[i]??0n))}}
for(let m=1;m<=9;m++)console.log(census(m))
```

## Structural sources and boundary

The [prefix-cut staircase chart](https://github.com/eliottcassidy2000/each-problem/commit/4db0deb1998e93cce1282ddbc7217caf57194e36) is the literal divergence ledger; the [span-gauge theorem](https://github.com/eliottcassidy2000/math/commit/bd64937ff6fb724623ee3f256aaa4338e36ffc5f) prices physical arc spans for Hamilton count; the [matching witness](https://github.com/eliottcassidy2000/math/commit/f22d9233a8f600fef65b572d06c12105e72f2f41) supplies an extremal high-H subfamily despite its exponentially small measure. The paired-cell construction retains independent binary switches without changing any flux, analogous to the [Ferrers Boolean staircase](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ferrers_boolean_staircase_refresh_20261210.md) and named matching shells. The [March lattice score giant law](https://github.com/eliottcassidy2000/each-problem/commit/c25e30333790d96413555ef0d648ea622fe36f3b) deals with random scores, not random realizations of this one score. Missing: the sharp leading entropy constant of the full pinned fiber and a lower bound on Hamilton paths in its typical realization. No unrestricted conjecture is established.
