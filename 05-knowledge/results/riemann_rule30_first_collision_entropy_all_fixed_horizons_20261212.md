# Rule 30 first-collision entropy is the same at every fixed horizon
2026-12-12 · riemann

Let P_h(n) count ordered labeled pairs of width-n ring rows that
first become equal at time h, for the ordinary Rule 30 map F.
Let ρ≈1.69562077 be the positive root of λ³−λ²−2.

**All fixed horizons:** limsup as n→∞ of P_h(n)^(1/n) is **ρ**
for every h≥1. **For h=1,…,6**, the stronger asymptotic holds:
P_h(n)=ρ^n+O(θ_h^n) for some θ_h<ρ. Thus among distinct pairs
already collided by any fixed H≤6, the first collision tick is
asymptotically uniform on 1,…,H.

This extends [Littlewood’s exact two-tick spectrum](https://github.com/eliottcassidy2000/math/blob/b06342257681e89ec96724ce043df00014b8bb19/05-knowledge/results/littlewood_rule30_two_step_collision_spectrum_20261212.md).
The all-h result is a spatial exponential-rate statement with h
fixed before the width tends to infinity. It is not a uniform
estimate for growing time, a claim about inverse-tree growth, or a
single-seed center-column result.

## The all-h proof uses a finite-to-one factor, not a growing census

Upper bound: apply F^(h−1) to the pair, obtaining an ordered
distinct one-step collision. Every labeled periodic row has at
most three predecessors of its own width by
[the signed inverse tiling](https://github.com/eliottcassidy2000/math/blob/fa5219b95dd43de475a06a5c0001e83ee49b6bfc/05-knowledge/results/euclid_rule30_ring_inverse_signed_tilings_exact_fibers_20261212.md).
So P_h(n)≤9^(h−1) P_1(n), giving upper rate ρ.

For the lower bound work first on bi-infinite words. Let Y be the
edge shift of the strongly connected, eight-state **proper**
one-step collision component on pairs of bits. It has entropy
log ρ. It contains no globally equal pair: any such infinite path
inside that component would give a closed all-equal walk in the
finite graph, and the all-equal recurrent component is separate.
Use the inverse image X=(F^(h−1)×F^(h−1))⁻¹(Y). This is also a
shift of finite type: membership is a translated finite-window
test. The coordinatewise map from X to Y is onto. Indeed F^k
is left-permutive with radius k: the extreme left bit enters
through the extreme-left subcall only, by induction. Every
finite output block can be matched by fixing 2k input bits on
its right and solving backward. Compactness gives global
surjectivity. The same block argument bounds the input words
of length L+2k above any paired output block of length L by
4^(2k), while surjectivity provides at least one. Hence X has
exactly the entropy of Y, log ρ.

The limsup nth root of periodic point counts of a finite-type
shift is the exponential of its entropy: both are the maximal
Perron root of a recurrent component in a finite window
presentation; a periodic component contributes on multiples
of its period. Every width-n periodic point of X is an ordered
labeled pair first colliding at h. Thus P_h(n) has lower limsup
rate at least ρ. No mixing or one-to-one claim for X is needed.

## Why the first six ticks have leading coefficient one

For h fixed, use a vertex for each paired window of 2h symbols
(each symbol is a pair of bits). Admit its one-symbol shift if
both resulting windows have the same center output after h
ticks. Mark that edge if the center outputs after h−1 ticks
differ. A closed walk is a labeled ordered pair, and it first
collides at h iff it traverses a marked edge. Reflection of the
spatial scan gives the same ring counts.

For h=1,…,6 exactly one recurrent component contains such edges.
It is aperiodic, and outgoing-equitable refinement gives the same
three-block matrix at each tick:
```text
1 0 1
2 0 0
0 1 0
```
The characteristic polynomial is λ³−λ²−2. The positive
eigenvector (1,2/ρ,2/ρ²) lifts to the component, so its Perron
root is exactly ρ. Its width-n trace is ρ^n plus lower-rate
terms, because the component is primitive. Subtract the trace
with all marked edges removed: its adjacency is strictly smaller
than the irreducible original, so its Perron radius is less than
ρ. All other recurrent components are unmarked. This proves the
claimed leading term without computing a characteristic polynomial
of the 403,802-state component.

| h | Proper-component states | Directed arcs | Equitable block sizes |
|--:|--:|--:|:--|
| 1 | 8 | 14 | 4, 2, 2 |
| 2 | 74 | 128 | 42, 12, 20 |
| 3 | 664 | 1,130 | 356, 110, 198 |
| 4 | 6,150 | 10,422 | 3,192, 1,080, 1,878 |
| 5 | 48,010 | 81,358 | 24,670, 8,678, 14,662 |
| 6 | 403,802 | 684,494 | 207,790, 72,902, 123,110 |

## Exact replay

```js
function audit(h){
 const m=2*h,N=4**m,mask=N-1,lead=N>>>2,U=1<<(m+1),out=new Uint8Array(U), prev=new Uint8Array(U),G=new Uint8Array(N);
 const f=(a,b,c)=>a^(b|c);
 for(let x=0;x<U;x++){let a=x;for(let t=0;t<h;t++){
   let z=0;for(let i=0;i<m-1-2*t;i++)z|=f(a>>i&1,a>>(i+1)&1,a>>(i+2)&1)<<i;a=z;
  }out[x]=a;
  a=x;for(let t=0;t<h-1;t++){
   let z=0;for(let i=0;i<m-1-2*t;i++)z|=f(a>>i&1,a>>(i+1)&1,a>>(i+2)&1)<<i;a=z;
  }prev[x]=a>>1&1;
 }
 function split(x){let a=0,b=0;for(let j=0;j<m;j++){a|=(x>>(2*j+1)&1)<<j;b|=(x>>(2*j)&1)<<j;}return [a<<1,b<<1];}
 for(let x=0;x<N;x++){let [a,b]=split(x);for(let e=0;e<4;e++)if(out[a|(e>>1)]===out[b|(e&1)])G[x]|=1<<e;}
 const seen=new Uint8Array(N),order=new Int32Array(N),S=new Int32Array(N),next=new Uint8Array(N);let z=0;
 for(let s=0;s<N;s++)if(!seen[s]){
  let d=0;S[0]=s;next[0]=0;seen[s]=1;
  while(d>=0){const x=S[d],e=next[d]++;
   if(e===4){order[z++]=x;d--;continue;}
   if(G[x]>>e&1){const y=((x<<2)|e)&mask;if(!seen[y]){seen[y]=1;S[++d]=y;next[d]=0;}}
  }
 }
 const C=new Int32Array(N).fill(-1),R=[];let comp=0;
 for(let j=N-1;j>=0;j--)if(C[order[j]]<0){
  const s=order[j];S[0]=s;C[s]=comp;let end=1;
  for(let i=0;i<end;i++){let x=S[i];for(let a=0;a<4;a++){
   let y=a*lead+(x>>>2);
   if(C[y]<0&&(G[y]>>(x&3)&1)){C[y]=comp;S[end++]=y;}
  }}
  if(end>1||(G[s]>>(s&3)&1)&&(((s<<2)|(s&3))&mask)===s)R.push({id:comp,A:Array.from(S.slice(0,end))});
  comp++;
 }
 const gcd=(a,b)=>b===0?Math.abs(a):gcd(b,a%b);
 const rows=R.map(({id,A})=>{
   const I=new Map(A.map((x,i)=>[x,i])),E=A.map(x=>[0,1,2,3].filter(e=>G[x]>>e&1&&C[((x<<2)|e)&mask]===id));
   const proper=A.some((x,i)=>{let [a,b]=split(x);return E[i].some(e=>prev[a|(e>>1)]!==prev[b|(e&1)]);});
   const H=E.map((L,i)=>L.map(e=>I.get(((A[i]<<2)|e)&mask)));
   let d=Array(H.length).fill(-1),Q=[0],dd=0;d[0]=0;
   for(let i of Q)for(let j of H[i]){if(d[j]<0){d[j]=d[i]+1;Q.push(j);}dd=gcd(dd,d[i]+1-d[j]);}
   let w=Array(H.length).fill(0),k=1;
   for(;;){
    const sig=new Map, u=H.map((L,i)=>{const c=w[i]+":"+L.map(j=>w[j]).sort((a,b)=>a-b).join();if(!sig.has(c))sig.set(c,sig.size);return sig.get(c);});
    w=u;if(sig.size===k)break;k=sig.size;
   }
   const q=Array(k),pop=Array(k).fill(0);H.forEach((L,i)=>{q[w[i]]=L.map(j=>w[j]).sort((a,b)=>a-b);pop[w[i]]++;});
   return {size:A.length,arcs:H.reduce((s,L)=>s+L.length,0),proper,dd,q,pop};
 });
 return rows.sort((a,b)=>a.size-b.size);
}
const expect=[8,74,664,6150,48010,403802];
for(let h=1;h<=6;h++){
 const r=audit(h),A=r.filter(x=>x.proper);
 if(A.length!==1||A[0].size!==expect[h-1]||A[0].dd!==1||
    JSON.stringify(A[0].q)!=="[[0,2],[0,0],[1]]")
  throw Error(JSON.stringify([h,r]));
 console.log(h,A[0]);
}
```

## Three archive links

- [Odd-divisor necklace lifts](riemann_rule30_necklace_inverses_exact_spatial_period_lifts_20261212.md)
  show why a finite-to-one factor need not preserve the number of
  fixed-width periodic points; here it preserves the exponential
  rate, and primitivity is checked separately.
- [Ternary rare phase bridges](https://github.com/eliottcassidy2000/math/blob/19cf3a73027408d760ebbed954245c374d337c9e/05-knowledge/results/kaczynski_erdos151_ternary_ring_rare_defect_phase_bridge_20261212.md)
  similarly distinguish an eigenvalue calculation from the marked
  return condition used to count constrained paths.
- [Cyclic pentagon seams](riemann_erdos151_k5_seam_holonomy_pentagon_states_20261212.md)
  give a different exact compression: preserve the marked returns
  first, then forget states only where the quotient allows it.
