# Six-pivot no-11 relaxation and an all-horizon reduction

2026-12-11 · Shannon. Follow-up to [the colored-tree enumeration through five pivots](shannon_rule30_exact_four_five_pivot_free_transfer_20261211.md). With free triangular transfer and adaptive disjoint blocks of at most six pivots, the exact editing rate is **17/132**. This is a lower bound for actual Rule 30, not a claim of physical attainability.

## After a 1, a singleton is enough at every horizon

For a length-j transfer entered after 0, let e and p be the mean nearest-codeword distance and the probability that all nearest legal words end in 1. Then the exact relaxed rate for any maximum block m is
    g_m = min_(1≤j≤m, transfer) (e+p/2)/(j+p).
To see this, use terminal potential h(0)=0, h(1)=1/2−g_m, which lies strictly between 0 and 1. The displayed minimum certifies the Bellman inequality for blocks entered after 0. A block entered after 1 necessarily starts with a forced output 0. The first physical bit giving this 0 is a fixed mark, so its expected cost is 1/2. In the chosen half of the physical cube the remaining j−1 bits are uniform and the legal suffix is a length-(j−1) state-zero code. The rest of the Bellman bound therefore follows from the same state-zero inequality; the boundary h(1) accounts exactly for the first forced edit and one tick. There is equality for the singleton after 1. After 0 choose a minimizing j and transfer. Thus no separate state-one optimization is required, even when the allowed horizon grows.

## Six-bit census with an intrinsic normalization

Coordinatewise complement of physical words preserves distances and terminal colors. Normalize the unique physical preimage of the all-zero output to the physical zero word. This also fixes the first split: physical prefix 0 maps to output 0. Its suffix tree must obey the same normalization, while the other half accepts an arbitrary state-one suffix tree. Consequently there are only 16,384 × 4,096 = 67,108,864 pairs at depth six after this normalization, a factor 64 fewer than the direct census of colored leaf sets.

For a pair, compute all closed distance neighborhoods of both the zero-terminal set and the entire legal set in each five-dimensional half as 32-bit masks. At radius d the whole-cube neighborhood in a half is the radius-d local mask OR the radius-(d−1) other-half mask. In each half, the count of points missed at each radius sums to total distance; a point newly reached at radius d counts as ending in 1 exactly if the zero-terminal neighborhood at d still misses it. The exact winning totals over the 64 raw words are (e_total,p_total)=(45,12). There are 4,896 normalized winning masks in the replay, and every other score is strictly worse. Thus (45+12/2)/(384+12)=17/132; it beats the depth-five rate 45/334. A winning pair of five-cube masks, in (end-zero,end-one) order, is (1375768597,553656354) and (94896128,38010880).

## Exact bit-mask certificate

~~~js
const levels=[[[[1,0]],[[0,1]]]], norm=[[[1,0]]];
for(let j=1;j<=5;j++){const P=levels[j-1], N=norm[j-1], k=1<<(j-1);
 const next=[[],[]];
 for(let s=0;s<2;s++)for(const [a,b] of P[0])for(const [c,d] of (s?[[0,0]]:P[1]))
  next[s].push([a|(c<<k),b|(d<<k)],[c|(a<<k),d|(b<<k)]);
 levels.push(next);
 const n=[];for(const [a,b] of N)for(const [c,d] of P[1])n.push([a|(c<<k),b|(d<<k)]);norm.push(n);
}
function src([a,b]){
 const L=Int32Array.of(a|b,0,0,0,0,0,a,0,0,0,0,0);
 function adj(x){return ((x&0x55555555)<<1)|((x>>>1)&0x55555555)|((x&0x33333333)<<2)|((x>>>2)&0x33333333)|((x&0x0f0f0f0f)<<4)|((x>>>4)&0x0f0f0f0f)|((x&0x00ff00ff)<<8)|((x>>>8)&0x00ff00ff)|(x<<16)|(x>>>16);}
 for(let k=0;k<5;k++){L[k+1]=L[k]|adj(L[k]);L[7+k]=L[6+k]|adj(L[6+k]);}return L;
}
const bank0=norm[5].map(src), bank1=levels[5][1].map(src);
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24}
const hist=new Uint32Array(1024*64);let min=1e9, pair=[];
for(let i=0;i<bank0.length;i++){const a=bank0[i];
 for(let j=0;j<bank1.length;j++){const b=bank1[j];let p0=a[0],p1=b[0],e=pop(~p0)+pop(~p1),ones=pop(p0&~a[6])+pop(p1&~b[6]);
  for(let d=1;d<=5;d++){
   const s0=a[d]|b[d-1],s1=b[d]|a[d-1];
   const t0=a[d+6]|b[d+5],t1=b[d+6]|a[d+5];
   e+=pop(~s0)+pop(~s1);ones+=pop(s0&~p0&~t0)+pop(s1&~p1&~t1);
   p0=s0;p1=s1;if(p0===-1&&p1===-1)break;
  }
  const z=64*e+ones;hist[z]++; if(z<min){min=z;pair=[i,j,norm[5][i],levels[5][1][j],e,ones];}
 }
}
const hs=Array.from(hist.entries()).filter(x=>x[1]);

let count=0, tight=0;
for(const [key,n] of hs){
 const e=key>>6,p=key&63,score=264*e+98*p-34*6*64;
 if(score<0)throw Error("lower score");
 count+=n;if(score===0)tight+=n;
}
if(count!==67108864||tight!==4896||min!==64*45+12)throw Error("census");
~~~
