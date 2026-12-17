# The first limiting defect facet ends at 0.1689117822 defects per eligible site

The [marked growing-wheel support law](https://github.com/eliottcassidy2000/math/blob/0ed833de6816806b28b734d43a899587756506a2/research/littlewood-gilbreath-wheel-defect-support-exact-rational-prices.md) identifies the limit with an iid fair-color optimization. The [first segment](https://github.com/eliottcassidy2000/math/blob/5738bdcd804371be4abc50d027cf5b540a5ba272/research/littlewood-gilbreath-alternating-wheel-first-defect-edge-marked-limit.md) and [two-wait improvement](https://github.com/eliottcassidy2000/math/blob/768f329e1d606529f53108f8eb213be7055665b1/research/gilbreath-growing-wheel-first-defect-edge-two-wait-insertions.md) give lower bounds for its length. There is a small reset that gives the actual limiting endpoint by a convergent exact series:

```
0.16891178212 < δ_* < 0.16891178227 .
```

Here δ_* is the largest defect density on the limiting support line r−2δ=1/2. It is the right derivative at ε=0 of the optimal score g(2−ε). The same reset also proves convergence of the individual finite-wheel endpoints.

## Four-letter renewal

Use the clipped max-plus update on four scores (last color, next expected parity), with score for an incorrect acceptance −1+ε. Work for 0≤ε≤1/4. Direct composition for the input `1100`, with matrix rows indexed by starting state, gives a max-plus matrix whose rows are additive translates of its first row, namely
```
(ε, 1+ε, −2+2ε, −1+2ε)
```
with row offsets (0, 3−ε, 2−ε, 1). Thus every incoming vector has normalized state (−1,0,−3+ε,−2+ε) after this block. The complementary `0011` gives the complementary state and has the same future expected score.

For an exact check of the matrix throughout the interval, entries are maxima of affine path scores, whose slope on a four-letter block is between 0 and 8 (at most one acceptance and one clipping term per letter). Evaluating at ε=0 and ε=1/64 therefore identifies the intercept and maximizing right slope at zero. The corresponding affine path gives the proposed entry as a lower bound everywhere. Evaluation at ε=1/4 agrees with that path; convexity of the maximum gives the matching upper bound between the endpoints. The replay checks all entries at those three prices.

Partition the iid input into disjoint four-letter blocks. Reset occurs independently with probability 1/8 per block. By complement symmetry we can start with the normalized state after `1100`. For each t≥0, let A_t be the sum of the right derivatives of the next block score increment over all histories of t nonreset blocks followed by any of the sixteen blocks. Then the renewal formula per input letter is
```
δ_* = Σ_(t≥0) A_t / (512·16^t).
```
Indeed the last reset has geometric age, and dividing the score per block by four gives the factor 512. The quantity is the derivative of the long-run support value because the series of derivatives is dominated absolutely: the unnormalized starting vector has slopes 0 or 1, and after n letters every path slope is between 0 and 1+2n. A block increment at age t consequently has derivative of absolute value at most 8t+9. This also controls difference quotients at zero, so differentiation commutes with the renewal average.

The primal interpretation is elementary convex support duality: for points with maximal r−2δ, the derivative when the price is decreased selects the largest δ among those points. The bounded set of density pairs has compact closed convex hull after taking limiting attainable pairs; the support values of its upper boundary are those of the growing-wheel limit. Greedy plus the two-deletion upper bound gives g(2)=1/2. Thus the exact series locates the endpoint of that supporting face, rather than only giving a lower bound from selected local edits.

## The finite-wheel endpoints converge too

First, the empirical frequency of every fixed consecutive color word in the eligible-site order tends to its iid fair frequency. To see this, count complete occurrences in a random integer window of scaled length L. Counting only those occurrences that fit inside differs from counting all starts inside by at most word length minus one. The expectation of the latter equals Hρ_y times the empirical eligible-site frequency. Pass to the marked Poisson limit at fixed L, then let L→∞ to remove the boundary error. For the Poisson word the expectation is its fair probability times L up to the same fixed boundary error.

The number of eligible sites in our full mod-4 wheel period is divisible by four. For each of the four cyclic block alignments, separate the periodic color tape into excursions from one reset to the next, allowing the alignment to look through the period boundary. Eventually all four alignments have resets: an alignment without any would contribute at least 1/4 to the mean probability of seeing no reset in T successive blocks, whereas the fixed-word frequency limit is (7/8)^T. Resetting the normalized state eliminates the incoming prefix, so the long-run score over a full period is the sum of completed excursion gains. Its right derivative at zero is likewise the sum of their derivatives, divided by the number of eligible sites. This is the finite-wheel far endpoint on its slope-two supporting line by the same support argument.

Average those four equivalent endpoint formulas. Excursions of length at most 2T+2 blocks give a bounded function of fixed consecutive color words, hence their normalized contributions converge to the corresponding iid contributions. A longer excursion has at most 1+8ℓ derivative over its entire ℓ blocks, because there are at most two units of path slope per letter and one unit from the post-reset starting vector. Moreover each of its block positions has at least T consecutive nonreset blocks strictly before it or strictly after it. Thus their total contribution per letter is bounded by a constant times the averaged fraction of these positions, whose limsup is at most 2(7/8)^T. Sending T→∞ shows convergence to the same renewal derivative. The proof uses fixed-word frequencies and bounded total excursion slope; it does not need an estimate for the longest reset-free stretch on an individual wheel.

## Integer replay

Through t=220 the series is 0.1689117821906571 to 16 truncated decimal places. The residual absolute value is at most (7/8)^(221)(8·221+65)/4 <7·10^(−11). For the finite calculation evaluate all candidate affine scores in units d=4096, ε=1/d: every path slope through the truncation is below d/2, which makes maximization lexicographic and the centered remainder equal the slope. Accumulate exactly via BigInts.

```js
const d=4096,l=2*d-1,T=220;
function step(a,c,D=d,L=l){
  const b=a.slice();
  for(let i=0;i<4;i++){
    const p=i>>1,k=i&1,j=2*c+(k^1);
    b[j]=Math.max(b[j],a[i]+D-((p^c)===k?0:L));
  }
  for(let k=0;k<2;k++){
    const x=Math.max(b[k],b[k+2])-L;
    b[k]=Math.max(b[k],x);b[k+2]=Math.max(b[k+2],x);
  }
  return b;
}
const AA=[[0,1,-2,-1],[3,4,1,2],[2,3,0,1],[1,2,-1,0]],
      BB=[[1,1,2,2],[0,0,1,1],[0,0,1,1],[1,1,2,2]];
for(const D of [1,4,64]){
  const e=D===1?0:1; // epsilon=0, 1/4, 1/64 respectively
  for(let i=0;i<4;i++){
    let a=Array.from({length:4},(_,j)=>i===j?0:-Infinity);
    for(const c of [1,1,0,0])a=step(a,c,D,2*D-e);
    if(a.some((x,j)=>x!==D*AA[i][j]+e*BB[i][j]))throw Error("reset matrix");
  }
}
const arr=[], idx=new Map();
function id(a){const k=a.join(",");if(!idx.has(k)){idx.set(k,arr.length);arr.push({a});}return idx.get(k);}
function tr(i){
  const u=arr[i];if(u.tr)return u.tr;
  let S=0,k=[];
  for(let j=0;j<16;j++){
    let a=u.a;for(let b=3;b>=0;b--)a=step(a,j>>b&1);
    const m=Math.max(...a),g=m-d*Math.round(m/d);
    S+=g;if(j!==3&&j!==12)k.push(id(a.map(w=>w-m)));
  }
  return u.tr={S,k};
}
let F=new Map([[id([-d,0,-3*d+1,-2*d+1]),1n]]),total=0n;
for(let t=0;t<=T;t++){
  const N=new Map();let H=0n;
  for(const [i,n] of F){
    const {S,k}=tr(i);H+=n*BigInt(S);
    if(t<T)for(const j of k)N.set(j,(N.get(j)||0n)+n);
  }
  total=16n*total+H; F=N;
}
const den=512n*(16n**BigInt(T)), scale=10n**16n;
const tailNum=14n**BigInt(T+1)*BigInt(8*(T+1)+65);
const tailDen=4n*16n**BigInt(T+1);
if(total*scale/den!==1689117821906571n)throw Error("partial sum");
if(tailNum*10n**11n>=7n*tailDen)throw Error("tail");
console.log("partial derivative 0.1689117821906571; tail < 7e-11");
```

This endpoint concerns the limiting wheel optimization, not the consecutive-prime distribution.
