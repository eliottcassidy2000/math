# The last flagged erasure and a weighted cut for the physical Fermat quotient

Only distinct raw slots at 274177 are available here, including the original ten plus 133547 and 135026. This is not a joint two-prime bound. We use the [physical response cycle](https://github.com/eliottcassidy2000/math/blob/d7c713fcfe8bfd8f3b9ee7d95b350c17b11dfc62/research/fermat_phase_large_probe_dihedral_slot_orbits_erdos_20261214.md), the [arbitrary-query comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/996352445b37e7f527b6f9fbaa2a0bebfa6b16fc/abstract-concepts/fermat-phase-quotient/nested-cut-staircase.md), and independently replay the [large-bank two-hole endpoint](https://github.com/eliottcassidy2000/math/blob/a20788c67636f3376146c93d75baaf48b67005c5/research/fermat_phase_physical_cut_cap_and_maximal_error_packing_20261214.md).

**Results.** At 68,360 wrong replies, the quotient can be recovered with exactly 274,174 selected slots. When one flagged erasure must also be tolerated, the exact minimum rises to **274,176**: every nonconstant physical slot must be kept. At intermediate error budgets a weighted distinct-column lower bound gives, for example, 3,881 additions at 1,000 wrong replies and 39,173 at 10,000.

## Distance and chosen holes
The physical response at slot k and phase t tests whether (2+2¹⁹·4ᵗk)²−2 is a square, counting zero as square. Rotating k by multiplication by 4 advances t; hence full row distances depend only on cyclic separation, up to sign. Every nonzero gap occurs across the quotient cells of four consecutive phases. Lag 14 gives the unique full distance minimum 136,722, with all other lags at least 136,758.

Correcting s wrong replies and f flagged erasures requires each cross-cell Hamming distance at least 2s+f+1: puncture f disagreements and compare radius-s balls. At s=68,360 and f=0 the 64 pairs (t,t+14) have one unit of slack each. Consequently removed columns must have disjoint **cut masks on those pairs**. All nonzero masks have even weight at least 18. Four could not fit, and three would require a lightest mask of weight 18 or 20 and all others of weight at most 28. Simultaneously rotate the lightest slot to its orbit minimum; the replay tests the ten representatives, with 14 final comparisons and no triple. Slots 257 and 219975 are outside the retained bank and have disjoint masks. Their omission cannot threaten a different lag because of the gap to 136,758. The constant zero slot can always be omitted. At f=1 there is no slack, and each of the 274,176 nonconstant columns spends at least one unit, proving the exact claimed total.

## A weighted Plotkin count
From the 1,920 cross-cell pairs discard just the 16 neighboring seams (4j+3,4j+4 modulo 64). For a slot of weight W with block weights a_i and seam cut count u, the charge is W(64−W)−Σ a_i(4−a_i)−u. The retained bank contributes 11,474, and the highest available score is 985, attained by 64 distinct physical slots. If H(m) sums the m best available scores, necessity gives H(m)≥1904(2s+1)−11474. The implied linear coefficient 3808/985 exceeds 15/4. The histogram gives lower bounds 68, 146, 378, 3,881 and 39,173 at s=20,40,100,1000,10000. This weighted count complements the [unweighted physical count](https://github.com/eliottcassidy2000/math/blob/058e43acfcf75ffaf77eb5e6932cc2a4b66d30ac/research/fermat_quotient_distinct_raw_cut_capacity_20261214.md); it need not be optimal away from the endpoint.

## Replay
```js
const {p,L,H,a,w,near}=(()=>{
const p=274177,P=new Uint8Array(p);for(let i=0;i<p;i++)P[i*i%p]=1;
let c=1;for(let i=0;i<19;i++)c=c*2%p;let L=new Uint32Array(p),H=new Uint32Array(p);
for(let t=0,q=c;t<64;t++,q=q*4%p)for(let k=0,x=2;k<p;k++,x=(x+q)%p)if(P[(x*x+p-2)%p]) (t<32?L:H)[k]|=1<<(t&31);
const pc=[0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4],a=new Int16Array(p),b=new Int16Array(p),near=new Uint8Array(p),anti=new Uint8Array(p);
const w=(k,t)=>((t<32?L:H)[k]>>>(t&31))&1;let hist={},best=[];
for(let k=0;k<p;k++){let W=0,C=0;for(let j=0;j<16;j++){
 let z=pc[((j<8?L:H)[k]>>>((j&7)*4))&15]; W+=z;C+=z*(4-z);
 near[k]+=w(k,j*4+3)^w(k,(j*4+4)%64);
 for(let z=0;z<4;z++)if(j<8)anti[k]+=w(k,j*4+z)^w(k,(j+8)*4+z);
}
a[k]=W*(64-W)-C;b[k]=C;hist[a[k]]=(hist[a[k]]||0)+1;}
let top=Math.max(...new Set(a));return {p,L,H,a,b,w,near,anti,hist,top};
})();
const B=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026]);
function must(ok){if(!ok)throw Error("certificate failed");}
function pc(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
const hd=Array.from({length:32},(_,j)=>{let d=0;for(let k=0;k<p;k++)d+=w(k,0)^w(k,j+1);return d;});
must(hd[13]===136722&&hd.every((x,j)=>j===13||x>=136758));
// Rotation 4 of a raw slot is rotation 1 of its phase row coordinate.
for(let k=0;k<p;k++) {const kp=4*k%p;
 must(L[kp]===((L[k]>>>1|H[k]<<31)>>>0)&&H[kp]===((H[k]>>>1|L[k]<<31)>>>0));}
const C=[],F=[],hist=new Int32Array(1000);
let min=64,base=0;
for(let k=0;k<p;k++){
 const l=(L[k]^(L[k]>>>14|H[k]<<18))>>>0,h=(H[k]^(H[k]>>>14|L[k]<<18))>>>0,z=pc(l)+pc(h);
 if(B.has(k))base+=a[k]-near[k];else hist[a[k]-near[k]]++;
 if(!k)continue;
 min=Math.min(min,z);if(z<=28)C.push([k,z,l,h]);
 if(z<=20){let i=4*k%p;while(i>k)i=4*i%p;if(i===k)F.push([k,z,l,h]);}
}
const dis=(x,y)=>!(x[2]&y[2])&&!(x[3]&y[3]);
must(min===18&&F.length===10);
let checks=0;
for(const x of F){
 const E=C.filter(y=>y[1]>=x[1]&&2*x[1]+y[1]<=64&&dis(x,y));
 for(const y of E)for(const z of E)
 if(x[1]+y[1]+z[1]<=64&&y[1]<=z[1]){
  checks++;must(!dis(y,z));
 }
}
must(checks===14);
const W=[257,219975].map(k=>C.find(x=>x[0]===k));
must(W.every(x=>x&&!B.has(x[0]))&&dis(W[0],W[1]));
must(base===11474&&hist[985]===64&&hist[984]===64&&!hist.slice(986).some(Boolean));
function lower(e){
 let needed=1904*(2*e+1)-base,m=0;
 for(let i=985;i>0&&needed>0;i--){
  const take=Math.min(hist[i],Math.ceil(needed/i));needed-=take*i;m+=take;
 }
 return needed>0?Infinity:m;
}
must([20,40,100,1000,10000].map(lower).join()==="68,146,378,3881,39173");
console.log({fullMinimum:hd[13],maxOmitted:2,tripleChecks:checks,lower1000:lower(1000)});

```
