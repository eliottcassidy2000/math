# Radius-two Lucas pulse prices are exact matching costs

**Proved for the aligned, projected pulse dictionary; replayed on actual consecutive primes.** [Euler's finite metric](https://github.com/eliottcassidy2000/abstract-structures/blob/1319b87381e509ed6048f832e6f5c2d87667db3c/cards/marked-ray-escape/gilbreath-phase-word-pulse-metric.md) counts actual permitted gates at each aligned high slot. [Gauss's parallel Newton transfer](https://github.com/eliottcassidy2000/math/commit/e5cacd21ce684babd1ec500eb7ee42317bae6caa) retains only the last r pending coefficients for a collar of radius r. Here radius two has a closed matching formula, and both radii one and two admit a bit-parallel replay over wide phase panels.

Write W=P−r, with P dyadic. In the retained phase order h=0,...,W−1, one gate is binom(h+c,j) mod 2, 0≤c≤r, 0≤j<P. Changing to the Newton basis binom(h,i) expresses this gate by coefficients binom(c,j−i) mod 2, truncated to 0≤i<W. This is Vandermonde; each basis coefficient is read with the same triangular binary subset transform (its inverse is itself). For r=2, c=0,1,2 thus yield exactly singletons, pairs at distance one, and pairs at distance two, with no other nonzero choices. End truncation only yields extra copies of singletons, and every listed pair occurs.

## Minimum price is number of marked coefficients minus maximum matching

For a Newton word with support S, let G(S) have an edge between two marked indices of distance at most two. Its exact pulse price is |S|−ν(G(S)), where ν is maximum matching size. The upper bound uses one pulse per matched pair and one per unmatched point. For the lower bound, represent singleton generators by edges to an extra hub; a chosen generator family is a graph with exactly the vertices in S of odd degree away from the hub. Decompose its edges into cycles and paths pairing odd vertices (possibly the hub once). Paths with two marked endpoints cost at least two unless those endpoints are directly adjacent in the distance-two graph and are paired by a one-edge path. Such one-edge paths form a matching. Paths to the hub cost at least one. This gives the stated lower bound.

Pair greedily in increasing marked order: if the first two remaining marks have distance at most two, pair them, otherwise discard the first as an unmatched point. For the exchange, if the first two are separately matched farther right, the two later partners both lie to the right of the second mark and at distance at most two from it. They can be paired instead, while pairing the first two with each other. If one of the first two is unmatched, exchanging a single edge suffices. At radius one the analogous rule counts the sum of ceiling half-length over runs of ones.

Process all M slots together. If b is the bitset of slots whose current coefficient is 1, and x,y mark slots whose greedy unmatched point is one or two columns old, set

    young = b & ~(x | y)
    next_y = x & ~b          (or zero for radius one)
    next_x = young

Each new unmatched point adds one to the price. Matching a later mark with it does not add another unit, and an unmatched point that expires was already paid for. At most one pending mark exists per slot. The computation uses a constant number of M-bit registers per coefficient, after the Newton transform.

## Prime tape replay

Use all the phase and aligned-block choices in [the sheared certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/24eaf880352b161b90d1cd4ff60cbe0bd4aea32b/cards/marked-ray-escape/gilbreath-sheared-pascal-support-certificate.md), whose pulse lemma requires n≥P(2M+1)+r actual half-gaps. Minimize the sum T of the exact prices across the M slots, over phase and candidate block. The inherited [first-failure collar](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md) gives at least T−r−1 odd skipped siblings on a route from one of the newest r+1 gaps. When the last earlier black depth is at most r it requires an actual source prime gap at least 2(T−r+1) for an even first orange arrival.

| P | M | r | least n | T | Toll lower bound | Necessary gap |
|--:|--:|--:|--:|--:|--:|--:|
|64|128|1|16,449|2,608|2,606|5,216|
|64|512|1|65,601|10,590|10,588|21,180|
|64|512|2|65,602|8,952|8,949|17,902|

One- and two-column costs can be compared against the independent transfer with 16,452 exact radius-two checks below. These are actual-prime fixed-collar certificates, not upper bounds on prime gaps, not a growing-collar result, and not a claim that a cheapest set of pulses forms a legal route.

## A compatibility-preserving multi-block extension

In [the two-block test](https://github.com/eliottcassidy2000/math/blob/c5fec7e7a2d1b5223a3973a9f9449b8fe2f4eb20/research/gilbreath_two_block_lucas_xor_toll_certificate_20261214.md), a pulse has the same low gate at each high block it hits. Use the same Newton coordinate change on b blocks and label each permitted generator by its allowed b-bit occupancy masks, respecting [the ordered-block constraints](https://github.com/eliottcassidy2000/math/blob/8bf29d3f47a29a58aec80665c92fa74a29382a8c/research/gilbreath_three_block_lucas_order_profile_toll_20261214.md). The sweep keeps br pending bits and enforces b target bits at a time; every update uses the full occupancy mask, not just separate marginal prices. Thus it computes the exact joint projected price with O(2^(br+b) times the number of named local generators) bit operations for the trellis, after generating its masks. Any omitted genuine mask would invalidate the bound; allowing extra masks only relaxes it. For a finite bank this is exact even if generator choices in different high slots are not jointly legal.

Concrete archive bridges: [graceful matching support](https://github.com/eliottcassidy2000/math/blob/c9800f81bc1e1e41e239aae9c898e9bbc4e2b3b7/05-knowledge/results/dynamics_labeling_entry_20261019/GRACEFUL_RELEASE_AND_MATCHING_SUPPORT.md) motivates preserving the endpoints rather than counting marks; [temporal phase transport](https://github.com/eliottcassidy2000/math/blob/3d3b0bd685c3241cae7317efe34fb4140edfe471/research/heraclitus_gilbreath_phase_time_antiderivative_hamming_transport_20261214.md) distinguishes adjacent cancellation from arbitrary equal syndrome; the ordered-block test above supplies a literal block-mask restriction, not merely an analogy.

## Replay (JavaScript)

```js
function groups(P,r){
 const W=P-r, G=Array.from({length:W},()=>new Set());
 for(let c=0;c<=r;c++)for(let j=0;j<P;j++){
   let edge=W,B=0;
   for(let k=0;k<=c;k++)if((k&c)===k&&j-k>=0&&j-k<W)edge=Math.min(edge,j-k);
   if(edge===W)continue;
   for(let k=0;k<=c;k++)if((k&c)===k&&j-k>=edge&&j-k<W)B|=1<<(j-k-edge);
   G[edge].add(B);
 }
 return G.map(s=>[...s]);
}
function scorer(P,r){
 const W=P-r;
 if(r===1)return bits=>{let n=0,covered=false;for(const b of bits){if(!b){covered=false;continue} if(!covered)n++;covered=!covered;}return n;};
 const G=groups(P,r),q=1<<r,A=new Int16Array(q),B=new Int16Array(2*q),INF=30000;
 return bits=>{A.fill(INF);A[0]=0;for(let i=0;i<W;i++){B.fill(INF);B.set(A);
   for(const g of G[i])for(let t=0;t<2*q;t++)if(t<(t^g)){
      let x=B[t],y=B[t^g]; B[t]=Math.min(x,y+1);B[t^g]=Math.min(y,x+1);
   }
   for(let t=0;t<q;t++)A[t]=B[2*t+bits[i]];
 }return A[0];};
}
function zeta(w){for(let d=1;d<w.length;d*=2)for(let i=0;i<w.length;i++)if(i&d)w[i]^=w[i-d];return w;}
function primeData(P,M){
 const N=P*(2*M+1),lim=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+1)),z=new Uint8Array((lim>>1)+1),a=[];
 for(let p=3;p*p<=lim;p+=2)if(!z[p>>1])for(let j=p*p;j<=lim;j+=2*p)z[j>>1]=1;
 for(let p=3;p<=lim&&a.length<N;p+=2)if(!z[p>>1])a.push((p>>1)&1);
 if(a.length!==N)throw Error("short sieve");
 const mask=(1n<<BigInt(M))-1n,C=Array.from({length:P},()=>[]);
 for(let y=0;y<P;y++){let x=0n;for(let t=0;t<=2*M;t++){
   x=((x<<1n)|BigInt(a[t*P+y]))&mask;
   if(t>=M-1){let v=x;for(let j=1;j<M;j*=2)v=(v^(v<<BigInt(j)))&mask;C[y].push(v);}
 }}
 return C;
}
function replay(P,M,r){
 const W=P-r,C=primeData(P,M), cost=scorer(P,r), bits=new Uint8Array(W);let T=Infinity,at;
 for(let s=0;s<P;s++)for(let w=0;w<=M;w++){
   const rows=zeta(Array.from({length:W},(_,h)=>{const y=(s-1-r-h)&(P-1);return C[y][w+(y<s-r?1:0)];}));
   let total=0;
   for(let k=0;k<M;k++){
     for(let h=0;h<W;h++){bits[h]=Number(rows[h]&1n);rows[h]>>=1n;}
     total+=cost(bits);
     if(total>=T)break;
   }
   if(total<T){T=total;at=[s,w];}
 }
 return {P,M,r,T,at,toll:T-r-1,gap:2*(T-r+1)};
}
function audit(){
 let count=0;
 for(const P of [2,4,8,16])for(let r=0;r<Math.min(P,7);r++){
    let W=P-r, bank=new Set(),cost=scorer(P,r),b=new Uint8Array(W);
    for(let d=0;d<=r;d++)for(let j=0;j<P;j++){
      let g=0;for(let h=0;h<W;h++)if((j&(r+h-d))===j)g|=1<<h;if(g)bank.add(g);
    }
    let dist=new Int16Array(1<<W).fill(-1), q=[0];dist[0]=0;
    for(let i=0;i<q.length;i++)for(const g of bank){let x=q[i]^g;if(dist[x]<0){dist[x]=dist[q[i]]+1;q.push(x);}}
    for(let x=0;x<(1<<W);x++){for(let h=0;h<W;h++)b[h]=(x>>h)&1;if(cost(zeta(b))!==dist[x])throw Error(JSON.stringify({P,r,x}));count++;}
 }return count;
}
function fastNarrow(P,M,r){
 const C=primeData(P,M);let T=Infinity,at=null;
 function pop(x){
  let k=0;while(x){let y=Number(x&0xffffffffn);x>>=32n;y-=(y>>>1)&0x55555555;y=(y&0x33333333)+((y>>>2)&0x33333333);y=(y+(y>>>4))&0x0f0f0f0f;k+=(Math.imul(y,0x01010101)>>>24);}return k;
 }
 for(let s=0;s<P;s++)for(let w=0;w<=M;w++){
  const rows=zeta(Array.from({length:P-r},(_,h)=>{const y=(s-1-r-h)&(P-1);return C[y][w+(y<s-r?1:0)];}));
  let x=0n,y=0n,n=0;for(const b of rows){const young=b&~(x|y);y=r===2?x&~b:0n;x=young;n+=pop(x);if(n>=T)break;}
  if(n<T){T=n;at=[s,w];}
 }
 return {P,M,r,T,at,toll:T-r-1,gap:2*(T-r+1),minDepth:P*(2*M+1)+r};
}
let c=0;for(const P of [4,8,16]){let f=scorer(P,2),W=P-2;for(let k=0;k<(1<<W);k++){const ar=Array.from({length:W},(_,i)=>(k>>i)&1);let x=0,y=0,t=0;for(const b of ar){const young=b&~(x|y);y=x&~b;x=young;t+=x;}if(t!==f(ar))throw Error([P,k,t,f(ar)]);c++;}} console.log(c);
console.log(fastNarrow(64,128,1));
console.log(fastNarrow(64,512,1));
console.log(fastNarrow(64,512,2));
```
