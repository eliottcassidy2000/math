# Rule 30 wing cancellation on a macroscopic pre-cut wedge

Combine the [asymmetric wing transients](https://github.com/eliottcassidy2000/math/blob/8663fec96fe61ec1396658d56ff77fa35964835b/research/fermat-rule30-asymmetric-dyadic-edge-strip-bounds.md) with the [shifted-midpoint comparison](https://github.com/eliottcassidy2000/math/blob/00a46f7b694ef611f3ac7cefd3f6ee85b1a742fe/research/rule30-shifted-row-dyadic-wing-cancellation-period-aligned.md). Shaving one ray from the left cutoff lets the allowed backward time shift grow from logarithmic to **one quarter of the midpoint scale**, while keeping both asymmetric strips. All statements concern the public single-cell initial condition.

Let N=2^k with k≥5. Set W_L=3k−7 and W_R=floor((3k+1)/2). For every 0≤d≤N/4 and |I|≤d, and for dyadic M≥N, let J(M;d,I) be the linear response at site I and time 2M−d of sources during M−d≤s<2M−d, omitting these strips: positions −s+j for 0≤j≤W_L, and s−j for 0≤j≤W_R. Then

    u_(4N−d)(I) + u_(N−d)(I) = J(N;d,I) + J(2N;d,I)       over F₂.

A given proposed period can be aligned by telescoping across an even number of doublings for its odd part, once k absorbs the two-part. This removes explicit edge contributions from the comparison; it does not determine the interior parity, nor prove a Rule 30 prize statement.

## Why the wedge is large

At the M−d cut, the extra inherited terms from L^M lie at I±M. Their inward distances are −d∓I, which are nonpositive throughout the wedge. A negative distance gives zero, and distance zero gives the boundary bit 1. These contributions are identical for the two consecutive shifted cuts. In particular no growth bound on inherited wing depth is needed.

For an omitted ray, put s=M−d+r and i=ε(s−j). Its trinomial response uses degree h=j+d−1−2r+εI of (1+z+z²)^(M−1−r). The ray is on the expected side of I, because j≤max(W_L,W_R)<N/2, s≥M−N/4 and |I|≤N/4. Nonnegative h is less than M, since h≤max(W_L,W_R)+2d−1<N. Frobenius removes the exponent M from this coefficient. The leftmost source may also need bit j+1, so the largest required left bit is 3k−6. Fermat's transient sum through this prefix is 3(2^(k−2)−1)=3N/4−3, already past by the earliest time N−d. The needed right prefix is periodic from time zero. Both needed periods divide N, so all included source bits agree between corresponding shifted half-blocks. This proves the cancellation twice over: inherited boundary and emitted boundary cancel separately.

The same argument applies for dyadic M≥N with d and both strip widths fixed from the first cut. This is the property that allows period-aligned telescoping across arbitrarily many consecutive half-blocks.

## Replay

Direct source masking and propagation check 620 shifted site/time comparisons, including the outer spatial sites at shift N/4.

```js
const O=1800n,rows=[1n<<O];for(let s=0;s<1024;s++){const x=rows.at(-1);rows.push((x<<1n)^(x|(x>>1n)));}
const bit=(x,i)=>Number((x>>(O+BigInt(i)))&1n);
function bulk(M,d,I,W,V){
 let v=0n;
 for(let s=M-d;s<2*M-d;s++){
  let src=rows[s]&(rows[s]>>1n);
  src&=~((((1n<<BigInt(W+1))-1n)<<(O-BigInt(s)))|(((1n<<BigInt(V+1))-1n)<<(O+BigInt(s-V))));
  v=v^(v<<1n)^(v>>1n)^src;
 }
 return bit(v,I);
}
let checks=0;
for(let k=5;k<=8;k++){
 const N=2**k,W=3*k-7,V=Math.floor((3*k+1)/2);
 for(let d of [0,1,N/8,N/4-1,N/4])for(let I=-d;I<=d;I++){
   const f=bit(rows[N-d],I)^bit(rows[4*N-d],I);
   if(f!==(bulk(N,d,I,W,V)^bulk(2*N,d,I,W,V)))throw Error([k,d,I]);
   checks++;
 }
}

if(checks!==620)throw Error(checks);
```
