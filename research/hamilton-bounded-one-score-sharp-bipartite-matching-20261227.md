# Sharp bounded-deviation Hamilton envelope inside one named score fiber

2026-12-27. The [span-weighted permanent theorem](https://github.com/eliottcassidy2000/math/commit/bd64937ff6fb724623ee3f256aaa4338e36ffc5f) extends down to exponent gamma=0. More strongly, its exact next constant is attained with **each score within one of the transitive staircase**, in a single named strong score fiber. No independent random arc reversals or logarithmically growing score deviation is necessary.

## Theorem

For every sufficiently large n there is a strong tournament T_n with sorted scores s_(i) satisfying |s_(i)-(i-1)|<=1 for all i, and

    H(T_n)/n! >= exp(-n log log n - o(n)).

Conversely every tournament with this bounded score deviation satisfies H(T)/n! <= exp(-n log log n + o(n)). Thus the maximum in the bounded-one score envelope has the sharp next constant 1: (1/log n)^n exp(o(n)). More generally a deterministic O(1) score deviation (with any fixed bound >=1) has the same extremal constant. The exhibited lower board lies in a specifically defined named score fiber, not an arbitrary fiber or a lower bound for uniform named scores.

## Upper bound including the endpoint gamma=0

The prefix-cut slack gives total backward span S=O(n²). Then R=O(n^(3/2)) by splitting spans at sqrt n. In the earlier tilted permanent proof choose alpha=log n-3loglog n, M=exp(alpha)=n/(log n)^3. The average reverse weighted row sum is <=R/n+S(M-1)/n²=O(sqrt n+n/(log n)^3)=o(n/log n); the weighted Brégman rounding error M log(n+1) is O(n/(log n)^2), also little-oh. The forward row average is <=n/alpha=(1+o(1))n/log n. With a dummy apex and endpoint telescoping, the result is H/n!<=(1/log n)^n exp(o(n)), exactly the same argument with gamma=0. It does not assume D varies with n.

## A single score fiber of strong matching reversals

Order the labels 1,...,n, forward arcs i->j for i<j. For even n=2m+2 force the extreme reverse arc n->1. Split the middle N=2m labels into A={2,...,m+1} and B={m+2,...,n-1}. Reverse the m pairs of a uniformly chosen bipartite perfect matching between A and B, and leave every other arc forward. Every original label is in exactly one reverse pair, so its named score is exactly n-i-1 on the lower-index half and n-i+1 on the upper-index half (relative to the baseline n-i). These named scores are the SAME for all m! matchings. Sorting changes the original staircase by at most 1, by monotonicity of order statistics. Strong connectivity is automatic: 1->every interior vertex->n->1, so every vertex can reach every other. For odd n insert one unpaired vertex immediately after 1, with all its incident arcs forward except no change to the extreme pair; the same strong proof works and its score is at baseline. Use an even middle block of n-3 labels and the path insertions below.

## Balanced run decoder: literal named descents and literal avoidance

Let r=floor(N/log N) and prescribe r increasing run sizes 2l_j, with l_j balanced integers (floor(m/r) or ceil(m/r)), sum l_j=m. For large N all l_j>=2. Partition A into r ordered groups of sizes l_j and independently do the same for B. Build run j by listing its A group increasing then its B group increasing. The concatenation of all r runs has EXACTLY r-1 descents: every boundary goes from a B label to an A label, whereas the interior of each run is increasing. Distinct ordered partitions give distinct permutations because their descent boundaries recover precisely the runs. The prescribed descent edges are vertex-disjoint, since every run has at least two vertices.

There are

    L=(m!/product_j l_j!)²

possible paths in this family. Stirling and balanced sizes imply log L=N log r-O(r log log N)=N log r-o(N). To see the main term, sum l_j log l_j=m log(m/r)+O(r/l_min), and the factorial remainder sum is O(r log log N).

For each named path, the random bipartite matching contains all k=r-1 specified descent pairs with probability 1/(m)_k >=m^-k. Conditional on this event, the remaining matching is uniform between the free shores of size m-k. The only forward adjacency that could be reversed inside a run is the SINGLE A->B transition between its final A and first B label. Within A or within B, no arc is ever reversed. There are <=r such forbidden pairs, and any specific free pair is in the remaining matching with probability 1/(m-k). Their endpoints in fact differ from those of the descents since l_j>=2, but the union bound needs only the count. Hence the probability of avoiding every forbidden forward transition is >=1-r/(m-k)=1-o(1). This is stronger than the polynomial avoidance bound for an unrestricted matching and uses the literal bipartite run mark.

For the full tournament prepend 1 and append n (and for odd n insert the extra unpaired label just after 1). All new connecting arcs are forward; the sole extreme reversal n->1 is not used. Therefore the expected number of these actual Hamilton paths is at least

    (1-o(1)) L m^(-k).

Since r=(1+o(1))N/log N, m=N/2,

    log L-k log m
      >= N log N-N log log N - N+o(N)
       = log N! - N log log N+o(N).

Replacing N by n changes the estimate by O(log n), negligible on the n-scale. Select a matching with at least its mean. This proves the theorem in a single fixed named strong score fiber. It is a statement about the extremal value among these boards (and the average under this restricted uniform matching measure), not a statement that all realizations in the score fiber are equally sampled by this matching construction.

## Exact small replay

For each even n<=12 enumerate all bipartite matchings after fixing the extreme pair. Count all Hamilton paths beginning at 1 and ending at n via the standard bitset DP on the middle vertices. Verify exact named score for all matching boards. The resulting numbers (including paths beyond the balanced-run subfamily) are:

|n|matching boards|min H_(1,n)|max H_(1,n)|total H_(1,n)|
|---:|---:|---:|---:|---:|
|4|1|1|1|1|
|6|2|5|5|10|
|8|6|29|37|198|
|10|24|233|389|7384|
|12|120|2489|5557|466200|

Replay:
```js
function check(n){let N=n-2,m=N/2,A=Array.from({length:m},(_,i)=>i+1),B=Array.from({length:m},(_,i)=>i+1+m),rows=[];function perm(b,k){if(k===b.length){let adj=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)adj[i]|=1<<j;function rev(i,j){adj[i]^=1<<j;adj[j]^=1<<i}rev(0,n-1);A.forEach((i,k)=>rev(i,b[k]));function pop(x){let c=0;while(x){x&=x-1;c++}return c}let sc=adj.map(pop);if(sc.some((s,i)=>s!==n-i-1+(i<n/2?-1:1)))throw Error("score");let len=1<<N,dp=new Float64Array(len*N);for(let i=0;i<N;i++)dp[(1<<i)*N+i]=1;for(let s=1;s<len;s++)for(let i=0;i<N;i++){let v=dp[s*N+i];if(!v)continue;let avail=(adj[i+1]>>1)&(len-1)&~s;while(avail){let bit=avail&-avail,j=31-Math.clz32(bit);dp[(s|bit)*N+j]+=v;avail-=bit}}let H=0;for(let i=0;i<N;i++)H+=dp[(len-1)*N+i];rows.push(H);return}for(let j=k;j<b.length;j++){[b[k],b[j]]=[b[j],b[k]];perm(b,k+1);[b[k],b[j]]=[b[j],b[k]]}}perm(B,0);return{n,boards:rows.length,min:Math.min(...rows),max:Math.max(...rows),sum:rows.reduce((x,y)=>x+y,0)}}for(let n of [4,6,8,10,12])console.log(check(n))
```

## Archive and boundaries

The [score staircase prefix-cut chart](https://github.com/eliottcassidy2000/each-problem/commit/4db0deb1998e93cce1282ddbc7217caf57194e36) keeps the same actual named score while allowing an interior matching choice. The [March named lattice-score source](https://github.com/eliottcassidy2000/math/commit/6a4a9ea47127649f61d51db62a153e73e72f27ee) and [giant-block theorem](https://github.com/eliottcassidy2000/each-problem/commit/c25e30333790d96413555ef0d648ea622fe36f3b) distinguish a fixed score fiber from uniform choice of the fiber. The [named empirical queue decoder](https://github.com/eliottcassidy2000/math/commit/5bfd6f6d1dd45b491030e894547c2cc22b5ded3f) motivates encoding whole increasing runs while paying for required literal transitions. This is a genuine count of actual physical paths in a strong tournament, not a formal binary digit or a statement about typical uniform-score fibers. No unrestricted Chan–Pak, Collatz or Gilbreath result.
