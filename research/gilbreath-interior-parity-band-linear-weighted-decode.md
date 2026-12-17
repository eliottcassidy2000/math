# Exact linear-time edits for an interior Gilbreath parity band

The [shifted suffix decoder](https://github.com/eliottcassidy2000/math/blob/2aa55a8f71d58499f41f019a75d74c0ce55a0b97/research/gilbreath-shifted-dyadic-band-exact-weighted-decode.md) minimizes raw parity edits to make [A,N) monochromatic. The same linear cost holds for **every contiguous interior band [A,B)**, including endpoints not aligned to any prescribed low-address block. The [staggered-endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/gilbreath/staggered-endpoint-parity-vs-fixed-width-overlap.md) is the right distinction: keep both endpoints rather than replacing the read by an entire suffix.

**Theorem.** For two nonnegative costs per raw site, the cheapest completion making Pascal output zero on [A,B) costs O(N) operations for a tape of length N. An arbitrary prescribed pattern on that interval is handled by one inverse Pascal transform of the pattern extended by zeros, then interchanging the two cost entries where that inverse is 1 (O(N log N) in general for the initial transform). The zero and monochromatic cases do not need that transform. To target a prescribed one, just translate by the raw address-0 unit; to allow either common color, make both costs at that address zero as a minimization over the color. One may pad a non-dyadic tape with free raw entries; no extra output constraints are imposed and later raw sites cannot affect earlier reports.

## One recursion on either side of a dyadic seam

For length 2h split the raw word as (u,v) and put z=u XOR v. The output is (P_h u,P_h z). If the interval is wholly left, the right raw coordinates are free and add coordinatewise minima to the left cost. If wholly right, optimize over u coordinatewise at fixed z and recurse on the XOR-combined costs, as in the suffix proof.

If it **crosses** the midpoint, P_h u is constrained on the suffix [A,h) but P_h z only on the prefix [0,B−h). The Pascal matrix is unit lower triangular, so that latter condition simply fixes z_i=0 for i<B−h. For these coordinates v_i=u_i, and their two new costs are sums of the matched left and right costs. At all later coordinates v_i is free and gives its minimum cost. That leaves one weighted suffix problem on u, not two coupled recursive calls. Each level scans at most half as many positions as the last. Keeping the achieving choices reconstructs exact raw edits.

## Census on the same consecutive-prime half-gap tape

At all endpoints through 1,000,000 with 2,048 known half-gaps, the following costs are exact minima over endpoints and either common color. The two ends matter even at fixed length:

| Band of depths | Minimum raw flips | First ending prime |
|---|---:|---:|
| [256,1280) | 358 | 37,483 |
| [512,1536) | 347 | 40,189 |
| [768,1792) | 356 | 52,627 |
| [1024,2048) | 455 | 406,559 |
| [256,1792) | 544 | 37,057 |
| [512,2048) | 574 | 32,987 |

For these particular aligned bands the low-digit Pascal inverse splits the calculation into 256 high lanes at once; a zero block remains zero under that inverse. The theorem itself makes no alignment assumption. These are finite edit distances, not asymptotic prime constraints or an extension of the leading-one verification record.

## Replay
```js

function interval(C,A,B){
 const n=C.length;if(A===B)return C.reduce((s,a)=>s+Math.min(...a),0);
 if(n===1)return C[0][0];
 const h=n>>1,W=[];
 const pair=(a,b)=>[Math.min(a[0]+b[0],a[1]+b[1]),Math.min(a[0]+b[1],a[1]+b[0])];
 if(B<=h){
   for(let i=0;i<h;i++){let a=C[i],b=C[i+h],z=Math.min(...b);W.push([a[0]+z,a[1]+z]);}
   return interval(W,A,B);
 }
 if(A>=h){
   for(let i=0;i<h;i++)W.push(pair(C[i],C[i+h]));
   return interval(W,A-h,B-h);
 }
 for(let i=0;i<h;i++){
   let a=C[i],b=C[i+h];W.push(i<B-h?[a[0]+b[0],a[1]+b[1]]:[a[0]+Math.min(...b),a[1]+Math.min(...b)]);
 }
 return interval(W,A,h);
}
function census(B,P,Q,bands) {
 const composite=new Uint8Array(B+1),g=[],end=[];
 for(let p=2,last=0;p<=B;p++){
    if(composite[p])continue;
    if(p*p<=B)for(let j=p*p;j<=B;j+=p)composite[j]=1;
    if(p>2){if(last){g.push(((p-last)/2)&1);end.push(p)}last=p;}
 }
 const table=bands.map(([A,B])=>Array.from({length:2},(_,r)=>Uint16Array.from({length:1<<Q},(_,w)=>interval(Array.from({length:Q},(_,j)=>!(r||j)?[0,0]:(w>>j&1)?[1,0]:[0,1]),A,B))));
 const out=bands.map(X=>[X,Infinity,0,0]);
 for(let n=P*Q-1;n<g.length;n++){
  const costs=new Uint16Array(bands.length);
  for(let r=0;r<P;r++){
   let w=0;for(let b=0;b<Q;b++)w|=g[n-b*P-r]<<b;
   for(let i=0;i<bands.length;i++)costs[i]+=table[i][Number(r!==0)][w];
  }
  costs.forEach((a,i)=>{let row=out[i];if(a<row[1]){row[1]=a;row[2]=end[n];row[3]=0;}if(a===row[1])row[3]++;});
 }
 return out;
}


function verify(){
 for(let n of [1,2,4,8])for(let a=0;a<=n;a++)for(let b=a;b<=n;b++)
 for(let t=0;t<1<<n;t++){
   const costs=Array.from({length:n},(_,i)=>(t>>i&1)?[1+i%3,0]:[0,1+i%3]);
   let best=Infinity;
   for(let x=0;x<1<<n;x++){
     let y=x;for(let h=1;h<n;h*=2)for(let j=0;j<n;j++)if(j&h)y^=(y>>(j^h)&1)<<j;
     if((y>>a)&((1<<(b-a))-1))continue;
     best=Math.min(best,costs.reduce((s,w,i)=>s+w[x>>i&1],0));
   }
   if(interval(costs,a,b)!==best)throw Error([n,a,b,t]);
 }
}
verify();

const r=census(1000000,256,8,[[1,5],[2,6],[3,7],[4,8],[1,7],[2,8]]);
if(r.map(x=>x.slice(1,3).join()).join("|")!=="358,37483|347,40189|356,52627|455,406559|544,37057|574,32987")throw Error("census");
```
