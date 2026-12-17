# Complete lock classification for two extra primes on 7#

Add any two distinct primes q<r beyond 7, retaining all six sieve primes. The leading 1 survives forever for every bank. **The latest first binary-tail fold is 35**, attained exactly at (17,37) and (17,53). The gap row is fold zero. For **every q≥41** the exact lock is **24**; this lower threshold is sharp because (37,41) locks at 25. This is a finite-sieve classification, not a result on consecutive primes.

Use the default fold in this table unless r is explicitly listed as an exception. For q>61 the default is 24. The threshold column is sufficient for the infinite part of the proof, not necessarily optimal.

| q | Default fold | Sufficient strict r threshold | Exceptions (r,fold) |
|---:|---:|---:|---|
| 11 | 27 | 74 | (13,21) (19,28) (23,26) (29,23) (41,26) |
| 13 | 26 | 70 | (19,24) (23,32) (31,24) (37,24) (53,32) |
| 17 | 34 | 87 | (19,32) (23,32) (29,27) (37,35) (53,35) |
| 19 | 26 | 69 | (29,28) (41,24) (53,24) |
| 23 | 31 | 80 | (29,33) (31,24) (37,25) |
| 29 | 28 | 71 | (31,24) (37,24) (61,26) |
| 31 | 24 | 62 | (37,26) (41,29) |
| 37 | 26 | 66 | (41,25) (53,24) |
| 41 | 24 | 62 | none |
| 43 | 24 | 62 | none |
| 47 | 24 | 61 | none |
| 53 | 24 | 61 | none |
| 59 | 24 | 60 | none |
| 61 | 24 | 60 | none |

## Infinite part and finite audit

Above 61, apply the [sharp two-deletion lock at 24](https://github.com/eliottcassidy2000/math/blob/9a07e8b2ee9f76ab56d6426919e86acfb6a9d2b5/research/gilbreath-two-large-extra-primes-exact-transfer-and-small-wheel-obstruction.md), sharpening its size condition by [odd spacing](https://github.com/eliottcassidy2000/math/blob/a4ba7440ffa99287fbb8884c8762b928f5fd6661/research/fermat-gilbreath-four-large-primes-sharp-40-and-even-spacing.md). Start at a surviving site and include the next 27 old gaps. The 27 later sites span 26 old gaps, with maximal diameter 120, too short for two odd multiples of either prime. Thus at most two deletions occur, leaving the required 26 sites. The prefix is unchanged because the first deletion by any added prime s is at 11s. The nonbinary extremal cell at fold 23 has a whole dependency window of at most 26 old gaps, so CRT places both named deletions without accidentally deleting even its first site.

For q≤61, first adopt q in the periodic tail, keeping q itself as a finite exception. Compute the exact [one-deletion lock](https://github.com/eliottcassidy2000/math/blob/5cd1e0778ccbb03d3e0f20bc475bbf20dfeb2d4a/research/littlewood-gilbreath-one-large-extra-prime-exact-transfer.md) T for that augmented tail. A depth-T cell needs at most T+2 old gaps after its first surviving site. Their later sites span at most T+1 gaps. Above half that diameter the later prime r removes at most one site in the window. The extremal witness at T−1 uses at most T+1 old gaps in total, so the CRT translation attaining it also preserves its first site. For the finite prefix use a second lower bound making the first r deletion lie later than the entire prefix dependency. That first possible deletion is r times the least integer greater than one coprime to 210q. Check the real prefix, including the retained q, through T.

Exactly 106 finite pairs remain below these sufficient thresholds. Fold their full periodic rows and their true finite prefixes together, rather than extrapolating from the large-r column. There are 28 exceptions. The computation checks the leading 1 through the lock; thereafter the binary tail and leading 1 are absorbing.

The archive distinctions are [coupled deletion cones](https://github.com/eliottcassidy2000/abstract-structures/blob/60bf2f639f9cc45c9c096f3a6ef7e8de5419d624/abstract-concepts/two-deletion-cones-finite-wheel-lock.md), [first-hit versus meeting](https://github.com/eliottcassidy2000/math/blob/e4935d69668d2c99367cab4bb079fd5cff9bd398/research/collatz-first-hit-and-disjoint-late-table-joins.md), and [CRT guard matching](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cross-hole-guard-matching-and-signed-separation.md): keep the true dependency address, test the joint first lock, and realize each extremizer on one physical translate.

## Exact replay

```js
function wheel(P){let g=[2];for(const p of P.slice(1)){let s=1,v=0;const h=[];for(let j=0;j<p;j++)for(const x of g){v+=x;s=(s+x)%p;if(s){h.push(v);v=0;}}g=h;}return g;}
const cp=(a,b)=>{for(;b;)[a,b]=[b,a%b];return a===1;};
function fold(a,cyc){return a.slice(0,cyc?a.length:a.length-1).map((x,j)=>Math.abs(x-a[(j+1)%a.length]));}
function bound(P,B=100){
 const g=wheel(P),l=g.length,p=P.at(-1),pm=P.reduce((a,b)=>a*b,1),m=i=>(i%l+l)%l;
 let bars=[Uint16Array.from(g)],mx=[Math.max(...g)];
 for(let t=1;t<=B;t++){let a=fold(bars.at(-1),true);bars.push(a);mx.push(Math.max(...a));}
 let t0=mx.findIndex(x=>x<=2),t1=0,arg=-1;
 for(let i=0;i<l;i++){let x=[g[i]+g[m(i+1)]],t=0;for(;;t++){
   if(mx[t]<=2&&x.every(z=>z<=2))break;if(t===B)throw Error("tail "+P);
   let a=bars[t],y=[Math.abs(a[m(i-t-1)]-x[0])];for(let j=1;j<x.length;j++)y.push(Math.abs(x[j-1]-x[j]));y.push(Math.abs(x.at(-1)-a[m(i+2)]));x=y;
 }if(t>t1){t1=t;arg=i;}}
 const S=new Set(P),a=[];let n=2,j=0;for(;n<=p;n++)if(S.has(n)||cp(n,pm))a.push(n);
 const N=a.length;for(;j<B+3;n++)if(cp(n,pm)){a.push(n);j++;}
 let z=a.slice(1).map((x,i)=>x-a[i]),prefix=-1;
 for(let t=0;t<=B;t++){if(z[0]!==1)throw Error("lead "+P+" "+t);if(t>=t1&&z.slice(1,N).every(x=>x<=2)){prefix=t;break;}z=fold(z,false);}
 if(prefix<0)throw Error("prefix");
 const T=Math.max(t1,prefix),prefixEnd=a[N+T+1];
 let span=0;for(let i=0;i<l;i++){let s=0;for(let j=0;j<T+1;j++)s+=g[m(i+j)];span=Math.max(span,s);}
 let min=2;while(!cp(min,pm))++min;
 return [p,l,t0,t1,arg,prefix,T,span,prefixEnd,min,Math.max(Math.floor(span/2),Math.floor(prefixEnd/min))];
}
function direct(q,r,B=100){
 const P=[2,3,5,7,q,r],pm=210*q*r,S=new Set(P),g=Uint8Array.from(wheel(P)),n=g.length;
 let t0=0,a=g,b=new Uint8Array(n);for(;;t0++){
  if(a.every(x=>x<=2))break;if(t0>=B)throw Error("tail "+q+" "+r);
  for(let i=0;i<n-1;i++)b[i]=Math.abs(a[i]-a[i+1]);b[n-1]=Math.abs(a[n-1]-a[0]);[a,b]=[b,a];
 }
 const c=[];let x=2;for(;x<=r;x++)if(S.has(x)||cp(x,pm))c.push(x);
 const K=c.length;for(let j=0;j<B+3;x++)if(cp(x,pm)){c.push(x);j++;}
 let z=c.slice(1).map((x,i)=>x-c[i]),pre=-1;
 for(let t=0;t<=B;t++){if(z[0]!==1)throw Error("leading "+q+" "+r+" "+t);if(t>=t0&&z.slice(1,K).every(v=>v<=2)){pre=t;break;}z=fold(z,false);}
 if(pre<0)throw Error("prefix");
 return [q,r,t0,pre,Math.max(t0,pre)];
}

const table=[[11,27,74],[13,26,70],[17,34,87],[19,26,69],[23,31,80],[29,28,71],[31,24,62],[37,26,66],[41,24,62],[43,24,62],[47,24,61],[53,24,61],[59,24,60],[61,24,60]], ex=[[11,[[13,21],[19,28],[23,26],[29,23],[41,26]]],[13,[[19,24],[23,32],[31,24],[37,24],[53,32]]],[17,[[19,32],[23,32],[29,27],[37,35],[53,35]]],[19,[[29,28],[41,24],[53,24]]],[23,[[29,33],[31,24],[37,25]]],[29,[[31,24],[37,24],[61,26]]],[31,[[37,26],[41,29]]],[37,[[41,25],[53,24]]]], got=[];
let total=0,max=0,w=[];
for(const [q,T,B] of table){
 const k=bound([2,3,5,7,q]);if(k[6]!==T||k[10]!==B)throw Error("tail transfer");
 const out=[];
 for(let r=q+1;r<=B;r++)if(Array.from({length:Math.floor(Math.sqrt(r))-1},(_,i)=>i+2).every(p=>r%p)){
   const z=direct(q,r).at(-1);total++;if(z!==T)out.push([r,z]);
   if(z>max){max=z;w=[];}if(z===max)w.push([q,r]);
 }
 if(out.length)got.push([q,out]);
}
const g=wheel([2,3,5,7]);const D=Math.max(...g.map((_,i)=>Array.from({length:26},(_,j)=>g[(i+j)%48]).reduce((a,b)=>a+b)));
if(D!==120||total!==106||max!==35||JSON.stringify(w)!=="[[17,37],[17,53]]"||JSON.stringify(got)!==JSON.stringify(ex))throw Error("classification");
```
