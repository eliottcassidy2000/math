# Physical-slot limits for high-error Fermat recovery

Keep the original ten large-prime Fermat slots and the two XOR slots 133547 and 135026. The only further queries allowed here are **distinct physical slots** modulo p=274177, in one fixed batch. No small-prime information is supplied.

* To recover the quotient, one physical slot cuts at most **994** cross-quotient phase pairs. This gives the lower bound (3840s−9652)/994, rounded up, on new slots for s wrong replies. Its leading coefficient is 1920/497, strictly larger than the arbitrary-question coefficient 15/4. The distinct-slot histogram strengthens it further at large read budgets.
* The exact largest correctable error count, for both the quotient and all 64 phases, is **68,360**.
* At that largest error count, both tasks need exactly **274,162 new slots**, i.e. all physical slots except **0, 257, 219975**, including the twelve already kept. No fourth physical slot can be omitted.

These are statements about finite phase reports, not primality. Use [Euler's nested point-set bounds](https://github.com/eliottcassidy2000/abstract-structures/blob/996352445b37e7f527b6f9fbaa2a0bebfa6b16fc/abstract-concepts/fermat-phase-quotient/nested-cut-staircase.md) alongside the new bound, especially for small s.

## The mixed-block penalty is a physical cost

Write b_i for the number of ones in the four phases of quotient i (0≤i<16), and a for their sum. The cut restricted to *different* quotients has size
```
a(64−a) − sum_i b_i(4−b_i).
```
The subtracted term is the within-quotient cut, which is useless for this obligation. A perfectly balanced block-constant binary question could reach 1024. The physical scan reaches only 994, at 96 slots. The retained twelve slots already contribute 11,572 across the 1,920 cross-quotient pairs. Each of those pairs needs final distance at least 2s+1. Summing yields the stated lower bound. With no repeated slots, sum the m largest eligible cut sizes rather than m copies of the largest one. This gives, for example:
```
wrong replies s :   100   500  1000   10000   50000
new slots below :   378  1934  3884   39194  197816
```
The row is a lower bound only. Neither its slope nor its staircase asserts that physical slots can attain it.

## Saturation occurs at a named cyclic lag

The large-prime bit is f(k4^j) up to a fixed nonzero multiplier on k, with f(x) the square-including-zero test of (2+x)^2−2. Multiplying the set of all physical slots by a nonzero factor permutes it. Consequently the full-bank distance between phases depends only on their cyclic lag h:
```
d(h) = number of x mod p with f(x) != f(4^h x).
```
Lag 14 is the unique minimizer among 1,…,32, with 136,722 separations; the second minimum is 136,758. Every lag-14 pair is cross-quotient, so both tasks have the same maximum error radius, floor((136722−1)/2)=68,360.

At that radius, every lag-14 pair may lose at most **one** separating slot. Give each physical slot a 64-bit mask of the lag-14 pairs it separates. Omitted slots need pairwise disjoint masks. The only zero mask is slot 0, and the smallest positive mask has size 18. Any triple of pairwise disjoint positive masks therefore has each size at most 28. The replay checks just that bounded pool: it finds disjoint masks for 257 and 219975, but no triple. The other lags have enough spare distance for these three deletions. This proves the exact omission and addition counts for both tasks.

## Replay

```js


function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");





const p=274177,sq=new Uint8Array(p),C=[];
for(let x=0;x<p;x++)sq[x*x%p]=1;
for(let j=0,c=2**19%p;j<64;j++,c=4*c%p)C.push(c);
const raw=Uint8Array.from({length:p},(_,x)=>sq[((2+x)**2-2+p)%p]);
const keep=new Set([...B,133547,135026]);
const hist=new Uint32Array(1025),pool=[];let D0=0,minSize=64,zeros=[];
for(let k=0;k<p;k++){
 const V=C.map(c=>raw[c*k%p]);
 let a=0,h=0;
 for(let j=0;j<64;j+=4){
  const b=V[j]+V[j+1]+V[j+2]+V[j+3];a+=b;h+=b*(4-b);
 }
 const cut=a*(64-a)-h;
 if(keep.has(k)){D0+=cut;continue;}
 hist[cut]++;
 let lo=0,hi=0,r=0;
 for(let j=0;j<64;j++)if(V[j]!==V[(j+14)&63]){
  if(j<32)lo|=1<<j;else hi|=1<<(j-32);r++;
 }
 if(!r)zeros.push(k);
 else {
  minSize=Math.min(minSize,r);
  if(r<=28)pool.push([k,lo,hi,r]);
 }
}
if(D0!==11572||hist[994]!==96||hist.slice(995).some(Boolean)||
 String(zeros)!=="0"||minSize!==18||pool.length!==63037)throw Error("cut scan");

const D=[];
for(let h=1,r=4;h<=32;h++,r=4*r%p){
 let f=0;for(let x=0,y=0;x<p;x++,y=(y+r)%p)f+=raw[x]^raw[y];D.push(f);
}
if(D[13]!==136722||Math.min(...D.filter((_,i)=>i!==13))!==136758)throw Error("lag scan");
pool.sort((a,b)=>a[3]-b[3]||a[0]-b[0]);
let pair=null,checked=0;
for(let i=0;i<pool.length;i++){
 const [x,a,b,c]=pool[i];if(3*c>64)break;
 for(let j=i+1;j<pool.length;j++){
  const [y,d,e,f]=pool[j];if(c+2*f>64)break;
  if((a&d)||(b&e))continue;
  checked++;pair??=[x,y];
  for(let l=j+1;l<pool.length;l++){
   const [z,g,h,s]=pool[l];if(c+f+s>64)break;
   if(!((a|d)&g)&&!((b|e)&h))throw Error("three disjoint omissions");
  }
 }
}
if(checked!==320||String(pair)!=="257,219975")throw Error("packing check");
function lower(s){
 let need=1920*(2*s+1)-D0,m=0;
 for(let c=994;c>0&&need>0;c--){
  const k=Math.min(hist[c],Math.ceil(need/c));need-=k*c;m+=k;
 }
 return need>0?Infinity:m;
}
if([100,500,1000,10000,50000].map(lower).join()!=="378,1934,3884,39194,197816")
 throw Error("physical staircase");

```

Archive draws: [weighted Walsh profiles](https://github.com/eliottcassidy2000/math/blob/3eb82434bab859434a69207e52a56fd1bc1d8f7e/05-knowledge/results/slack_seminar_walsh_cap_five_weighted_affine_rank_20261210.md) for separating an aggregate total from the allowed weighted profile; [quartic tetrahedral lifts](https://github.com/eliottcassidy2000/math/blob/3eb82434bab859434a69207e52a56fd1bc1d8f7e/05-knowledge/results/zsigmondy_quartic_tetrahedral_63_20261201/README.md) for retaining individually named edge discrepancies; and [the pointed Boolean-path arc module](https://github.com/eliottcassidy2000/math/blob/3eb82434bab859434a69207e52a56fd1bc1d8f7e/07-reflections/lrc-pointed-six-bidirected-p4-cocycle-and-h1-closure-gate-codex-20260816.md) for reading a structured bank in its intrinsic arc coordinates rather than as unsigned counts. The lag-14 masks are exact physical incidences, not analogies or a proposed decoding algorithm.
