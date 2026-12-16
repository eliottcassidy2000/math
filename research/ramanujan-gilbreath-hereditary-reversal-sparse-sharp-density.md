# First reversals on hereditarily increasing Gilbreath catalogues are sparse

Fix r≥3 and an increasing real catalogue of K labels. Assume **hereditary positivity through order r−1**: on every ordered (s+1)-subset, its signed Pascal difference of order s is positive, for each s≤r−1. Consequently all comparisons before order r go up on every selected subset, and a first reversal at order r is exactly a negative signed Pascal difference there. The same upper bounds include equality at order r.

**Adjacency law.** If an (r+1)-subset has a nonpositive order-r difference, its two largest selected labels must be **consecutive in the source catalogue**. Thus there are at most C(K−1,r) such subsets, fraction (r+1)/K. This leading constant is sharp as K tends to infinity at fixed r: the powers of r−1 already have C(K−1,r)−O_r(K^{r−1}) strict reversals. In relative terms the best possible fraction is (r+1)/K+O_r(K^−2). The asymptotic lower bound concerns strict reversals, not merely ties.

## Why the adjacency mark is compulsory

Suppose the selected labels are x0,…,x_(r−2),u,w and there is a catalogue label v strictly between u and w. Apply the local Newton identity in the [sharp d+2 catalogue proof](https://github.com/eliottcassidy2000/math/blob/c816b9809f069516b917dfb1e61c0b814eaf5a19/research/gilbreath-sharp-d-plus-two-catalogue-rigidity.md). Interpolate the first r−1 labels by P at indices 0 through r−2. The three order-(r−1) differences a,eps1,eps2 on its windows (prefix,u), (prefix without its last label,u,v), and (prefix without its first label,v,w) are all positive by the hereditary premise. The target order-r difference is exactly

    (r−1)^2 (P(r−1)−P(r−2)) + (r²−3r+1)a + (r−1)eps1 + eps2.

The Newton coefficients of positive order in P are positive. Every term above is positive for r≥3. This excludes the reversal. Counting the possibilities for the final adjacent pair and choosing the r−1 earlier labels gives C(K−1,r).

For sharpness let x_i=(r−1)^i. The backwards binomial pairing from the [power-template proof](https://github.com/eliottcassidy2000/abstract-structures/blob/85bec79a0221d7a231222b4311c9dca9428976f5/concepts/guarded-computation/gilbreath-consecutive-prime-triangles-sharp-power-base.md) gives all lower signs strictly positive on every subsequence, including when the leading pair ties. When the final two indices are consecutive, their net contribution to the order-r difference is −x_(i_(r−1)). If the gap from the third-last selected exponent to the second-last is at least L=1+ceil(log_(r−1)(2^r)), all older terms together have absolute value less than x_(i_(r−1)). This gives at least C(K−L,r) strict reversals, proving the leading constant.

## Any named or unnamed comparison at depth d

For selected (d+1)-sets, d≥r, a fixed comparison window at order r has a nonpositive difference on at most fraction (d+1)/K. This counts a prescribed adjacency of two neighboring slots in the selected set, by collapsing that adjacency. To have at least one nonpositive at order r, the fraction is at most (d−r+1)(d+1)/K. This leading constant is also sharp at fixed d,r: on the same geometric catalogue a window with the required adjacency and sufficiently large preceding selected gap is negative; at most O_(d,r)(K^{d−1}) selections per window violate the gap requirement after imposing the adjacency. Pairwise intersections of two different adjacency requirements are O_d(K^{d−1}), even if they share one label. Inclusion-exclusion therefore recovers the upper bound at leading order.

For the entire order-r row to be nonpositive, every one of those adjacencies is compulsory. The last d−r+2 selected labels must then form a consecutive run in the source; at most C(K−d+r−1,r) selections can qualify. This is only an upper bound for the whole-row event, not a claim of its sharpness.

The distinction is between a single uniform sign requirement and a quantitative failure set with a named adjacency. An analogous archive move is [padding transparency for balanced tournament arcs](https://github.com/eliottcassidy2000/math/commit/d600b68543dcb90b04458fc9616aa924cfedc1ff): deletion only matters when it erases a marked interface. Here the removed intermediate label is an actual positive certificate, not an analogy between tournament counts and Pascal differences.

This is a catalogue probability for a **uniformly counted** choice of subset, not a distribution theorem for the subset selected by [Banks–Freiberg–Turnage-Butterbaugh](https://www.impan.pl/shop/publication/transaction/download/product/83188). The cited sieve guarantees a fixed unknown subset, and need not give that subset the catalogue frequencies. Nothing here excludes mixed patterns in actual prime blocks or controls the left edge at 2.

## Replay
```js

const C=(n,k)=>{if(k<0||k>n)return 0;let z=1;for(let j=1;j<=k;j++)z=z*(n+1-j)/j;return z;};
function picks(n,k,cb,b=[],from=0){
 if(b.length===k){cb(b);return;}
 for(let i=from;i<=n-(k-b.length);i++)picks(n,k,cb,[...b,i],i+1);
}
function D(a){let s=0n;for(let i=0,r=a.length-1;i<=r;i++)s+=(i%2===r%2?1n:-1n)*BigInt(C(r,i))*a[i];return s;}
for(let r=3;r<=6;r++)for(let K=r+2;K<=16;K++){
 const x=Array.from({length:K},(_,i)=>BigInt(r-1)**BigInt(i));
 const L=1+Math.ceil(r/Math.log2(r-1));
 let count=0;
 picks(K,r+1,I=>{
  const y=I.map(i=>x[i]);const z=D(y),adj=I[r]===I[r-1]+1,far=I[r-1]-I[r-2]>=L;
  if(z<=0n&&!adj)throw Error("adjacency");
  if(adj&&far&&z>=0n)throw Error("sharp family");
  if(z<=0n)count++;
 });
 if(count>C(K-1,r)||count<C(K-L,r))throw Error("count");
}

```
