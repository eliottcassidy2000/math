# Sharp span-weighted Hamilton suppression in near-transitive score fibers

2026-12-27. The [uniform named score giant](https://github.com/eliottcassidy2000/each-problem/commit/c25e30333790d96413555ef0d648ea622fe36f3b) has an almost transitive sorted score chart in the sense of prefix slack, though its realizing tournaments can be strong. A diagonal exponential tilt retains the *total backward span*, rather than only the count of backward arcs. It closes the O(n) exponent gap between the previous run encoding and the independent-reversal construction.

All logarithms in this note are natural.

## General theorem

Fix 0<gamma<1 and a sequence epsilon_n->0, epsilon_n>=0. If a tournament on n labels admits an ordering with total backward span

    S=sum_{j>i, j->i} (j-i) <= n^(2+gamma+epsilon_n),

then uniformly throughout this class

    H(T)/n! <= ((1/(1-gamma)+o(1))/log n)^n.

Conversely, for every fixed gamma in this range, there are strong tournaments whose scores in an order differ from the transitive staircase by O(n^gamma), with S in that order O(n^(2+gamma)), and

    H(T)/n! >= ((1/(1-gamma)-o(1))/log n)^n.

Thus the leading loss n log log n and next coefficient -n log(1-gamma) are sharp for this deterministic envelope. This is an extremal existence assertion, not a lower bound for a typical uniform-score fiber.

In particular, with probability 1-o(1) over a uniformly chosen feasible NAMED integer tournament score vector, EVERY realization satisfies

    H(T)/n! <= ((2+o(1))/log n)^n.

The same is true conditioned on an interior (strong) score since its probability tends to 1/e. The near-transitive-score envelope at exponent gamma=1/2 is sharp even among strong tournaments; there exist strong scores with that count. No typical uniform-score lower bound is claimed.

## The physical prefix-cut observer

Sort scores increasingly, s_1<=...<=s_n. Write delta_k=sum_{i<=k}s_i-binom(k,2). In every realization delta_k is the exact number of arcs from the lower score shore to the higher score shore, against the descending-score transitive order. (Internal arcs account for binom(k,2).) Each backward arc contributes to delta_k at exactly as many cuts as its span. Hence S=sum_{k<n}delta_k is fixed by the named sorted scores, with no residual orientations involved. This is the same physical cut register as the [staircase completion walls](https://github.com/eliottcassidy2000/each-problem/commit/4db0deb1998e93cce1282ddbc7217caf57194e36), with an added weighted observer, not a claim that the score determines H.

If |s_i-(i-1)|<=D, then 0<=delta_k<=kD and S<=n²D/2. For total backward arc count R, split spans at h=ceil(sqrt(S/n)) (if S=0 take h=1) to get R<=nh+S/h=O(n+sqrt(nS)). Thus under the theorem's S bound R=o(n²/log n). This is where preserving the physical span improves a mere reversed-arc count.

## Weighted Brégman bound

Add a dummy vertex * with arcs to and from every original vertex; the (n+1)-site adjacency has a permanent at least H, since each Hamilton path extends uniquely to a cycle through *. On original labels in the given order put a positive weight on each permitted arc i->j:

    W_ij=exp(-alpha(j-i)/n),

and weight the dummy arcs by 1. Every legal Hamilton path has product exp(-alpha(last-first)/n)>=exp(-alpha), by telescoping. Therefore H<=exp(alpha) per(W).

We use the classical [Brégman inequality, entropy proof by Radhakrishnan (1997)](https://doi.org/10.1006/jcta.1996.2727) for 0-1 matrices. A simple real-weight extension is enough here. If B has entries in [0,1] and row sums r_i (size N), fix all other rows, maximize the linear permanent expression over the row polytope 0<=x_j<=1, sum x_j<=ceil(r_i). Its vertices are 0-1 vectors: two fractional coordinates permit opposite perturbations, and a single fractional coordinate cannot be the vertex of an active integral-sum constraint. Thus sequentially round all rows without decreasing the permanent or exceeding the original row ceilings. Brégman gives

    per(B)<=product_i (ceil(r_i)!)^(1/ceil(r_i))
           <= product_i (r_i+C log(N+1))/e

with the convention that a zero row gives permanent zero and an absolute C from Stirling. The geometric mean of 1,...,k increases with k; the inequality follows from log(k!)<=k log k-k+O(log(k+1)), so the displayed additive O(log N) is uniform including k=1. The final e is a factor per row. Applying AM--GM to B=W/M where M=max weight<=exp(alpha) yields

    per(W) <= [ ( sum W_ij/N + C M log(N+1) ) / e ]^N.

This proof handles the actual fractional weights without pretending they are ordinary integer row degrees.

## Choose the tilt from the exact span

Take alpha=(1-gamma-epsilon_n)log n-3loglog n, positive for large n. Forward weighted sum is <= n sum_{h>=1} exp(-alpha h/n) <= n²/alpha. For reverse edges convexity of exp gives, for 0<=h<=n,

    exp(alpha h/n) <= 1+(exp(alpha)-1) h/n.

Thus their entire weighted mass is <=R+(exp(alpha)-1)S/n. The S bound makes the second term <=n²/(log n)^3, while R=O(sqrt(nS)+n) is o(n²/log n). Dummy arcs add 2n. Consequently

    sum W_ij <= (1+o(1)) n²/alpha,
    M log(n+2)=O(n^(1-gamma)/(log n)^2)=o(n/log n).

Use N=n+1 in the weighted permanent inequality. Taking logs, exp(alpha) and the one extra factor cost only O(log n)=o(n). Stirling for n! then gives

    log(H/n!) <= -n log(alpha)+o(n)
               = -n log log n - n log(1-gamma)+o(n).

This yields the exact next constant, improving run encodings that inspect only R or sacrifice a logloglog term. The exponential potential is an analytic endpoint gauge; it changes the row norm calculation but adds only a boundary factor to each physical path.

## Matching strong construction

Start with the transitive order, independently reverse each edge with probability q=n^(gamma-1), let p=1-q, t=q/p and a=log(1/t)=(1-gamma)log n+o(1). The independent biased orientation gives

    E H=p^(n-1) sum_d A(n,d)t^d
        =p^(n-1)(1-t)^(n+1) sum_{m>=0} (m+1)^n t^m,

where A(n,d) are Eulerian numbers. For completeness, count arbitrary assignments of n named labels to [0,m]; sort by assigned value, breaking ties by label. A permutation with d descents requires strict value increases at d boundaries; its assignments number binom(m+n-d,n), with zero if m<d. Summing over m yields t^d/(1-t)^(n+1), proving the identity.

Choose one summand m=floor(n/a). Then (m+1)^n exp(-am)>=(n/a)^n exp(-n) and log[p^(n-1)(1-t)^(n+1)]=O(-nq)=o(n). Therefore

    E H/n! >= ((1/(1-gamma)-o(1))/log n)^n.

This alone would not guarantee the maximizing board has the required score chart. Condition on any individual named Hamilton path occurring; at most two incident arcs per vertex are forced, all remaining arcs retain independent reversal probability q. By the binomial exponential bound, uniformly in the conditioned path the number of incident reversals at every vertex is <=2n^gamma+2 with probability 1-o(1) (failure <=n exp(-c n^gamma)). Hence each score differs from its staircase value by O(n^gamma). Likewise a cut with smaller shore k has at least k(n-k-2) unforced cross edges. The probability that some cut is one-directional is bounded by 2 sum_{1<=k<=n/2} binom(n,k) p^[k(n-k-2)] =o(1), since q n=n^gamma grows faster than log n. Thus the good strongly connected score-envelope event G has probability 1-o(1) conditional on EVERY successful Hamilton path.

Sum the path indicators to obtain E[H 1_G]>=(1-o(1))E H, and select a good actual board. Its score deviations remain O(n^gamma) after sorting (order statistics are monotone under a uniform coordinate perturbation). In its original transitive order the backward span is O(n * n * n^gamma)=O(n^(2+gamma)); the same holds in sorted score order by the prefix identity. This proves the sharp constant on the deterministic class. It does not make the biased orientation measure uniform on feasible lattice scores.

## Transfer to uniform named scores

The forest polynomial [exact lattice measure](https://github.com/eliottcassidy2000/each-problem/commit/c25e30333790d96413555ef0d648ea622fe36f3b) gives at least n^(n-2) feasible score vectors (spanning trees). Hence the probability that iid uniform coordinates in {0,...,n-1} form a feasible score vector is >=n^-2, and their conditioning is precisely the uniform named score law. For each integer threshold z the empirical CDF count is Bin(n,(z+1)/n). Hoeffding plus union across n thresholds with D=C sqrt(n log n), C sufficiently large, gives failure o(n^-2) of max threshold discrepancy <=D. It therefore survives conditioning and implies max_i |s_i-(i-1)|<=D+1. Thus every realization of a typical such score has S=O(n^(5/2)sqrt(log n)). Take gamma=1/2 with epsilon_n=O(loglog n/log n). The sharp deterministic upper becomes (2/log n)^n up to an exp(o(n)) factor. The same concentration holds conditioned on strong score because its probability tends to 1/e; the giant after removing the two O_P(1) ordinal tails has the same envelope at its own size n-O_P(1). This bounds the giant's Hamilton count universally over realization fibers without supposing the uniform-score and uniform-board measures coincide.

## Replay and cross-topic structure

Exact enumeration of all 1098 boards at n=2..5 verifies S=sum prefix slacks in their own score order. For independent reversal q=1/3, the Eulerian polynomial integer numerators of E H over 3^(n-1) for n=2..8 are 3,13,75,541,4683,47293,545835. These are direct finite checks, not the asymptotic proof.

```js
let count=0;for(let n=2;n<=5;n++){let e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);for(let mask=0;mask<1<<e.length;mask++){let s=Array(n).fill(0);for(let k=0;k<e.length;k++){let [i,j]=e[k];s[(mask>>k)&1?i:j]++}let order=Array.from({length:n},(_,i)=>i).sort((a,b)=>s[a]-s[b]||a-b),rk=Array(n);order.forEach((v,i)=>rk[v]=i);let span=0;for(let k=0;k<e.length;k++){let [i,j]=e[k],a=(mask>>k)&1?i:j,b=a===i?j:i;if(rk[a]<rk[b])span+=rk[b]-rk[a]}let pref=0,S=0;for(let k=1;k<n;k++){pref+=s[order[k-1]];S+=pref-k*(k-1)/2}if(S!==span)throw Error("span");count++}}console.log(count);
let A=[1n];for(let n=2;n<=8;n++){let B=Array(n).fill(0n);for(let k=0;k<n;k++)B[k]=BigInt(k+1)*(A[k]??0n)+BigInt(n-k)*(A[k-1]??0n);A=B;console.log(n,String(A.reduce((z,a,k)=>z+a*2n**BigInt(n-1-k),0n)),String(3n**BigInt(n-1)))}
```

Archival lenses: the [March 22 lattice score source](https://github.com/eliottcassidy2000/math/commit/6a4a9ea47127649f61d51db62a153e73e72f27ee) distinguishes volume from physical score labels; the [November Brégman audit](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/paleyeven_20261109/audit/bregman_check.py) provides the original row-sum method on regular-tournament doubles; the [signed Collatz contact tariffs](https://github.com/eliottcassidy2000/math/commit/7225bea45d323e9be2b5809145cf6eb9cdac1cf5) use an endpoint-potential gauge to remove redundant asymmetry in named transitions. Here exponential diagonal conjugation uses exactly that telescoping property on a different carrier, and the score controls the weighted total span. The missing typical-score lower requires new information within the realization fiber; no deterministic Chan--Pak coverage result or unrestricted Collatz proof follows.
