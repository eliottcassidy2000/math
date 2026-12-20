# Exact cost of identifying the whole linked tape versus just the seed

The [linked wheel acquisition](https://github.com/eliottcassidy2000/math/blob/1239eab974f3d98f9a45d31f5b04348d96614ac6/research/gilbreath-row110-linked-wheel-online-acquisition.md) needs 44 exact gap queries to identify the row-110 seed with wheel primes through 47, and three with wheel primes through 1021, on the honest prime replies. Keeping the identical observation model, the *whole raw tape* has a much larger exact **worst-case** acquisition cost over all compatible completions.

Build the layered position graph from starting prime 3 and the supplied band/parity at each site; exclude composites divisible by test primes (the test prime itself is allowed). Remove dead paths backward. On this prefix the reachable terminal is a singleton **3,681,151** under either wheel, so the last prime is inferred rather than read. Split at every singleton layer. Each segment with more than one path is a bubble, and the whole feasible set is a Cartesian product of those path sets: all independent choices meet at the shared singleton vertices.

| Wheel primes through | Nontrivial bubbles | Maximum bubble length | Minimum fixed queries for all gaps | Minimum worst-case adaptive queries for all gaps |
|---:|---:|---:|---:|---:|
| 47 | 11,893 | 10 | **13,956** | **13,955** |
| 1021 | 868 | 3 | **883** | **883** |

For one bubble, enumerate path words (each step reads a two-choice gap or a singleton). A fixed bank must separate all words by its coordinate projection. An adaptive bank has local decision-tree recurrence 1+min over a splitting coordinate of the maximum of its two residual costs. The exact global costs add. For a fixed bank a failure of separation in one bubble can be combined with identical answers everywhere else. For an adaptive bank an adversary maintains the product of residual sets and answers a query in one factor so that its remaining optimal local cost decreases by at most one. Conversely solve each factor in sequence. This proves the lower bounds even against adaptive interleaving between bubbles.

The adaptive gain at 47 comes entirely from one four-path bubble, zero-based layers 56,601–56,608. The unordered words written high bit first are 1011000, 0111000, 0001011, 0000111. They need three fixed coordinates but two adaptive reads: query their common discriminator, then one of two distinct within-branch bits. This exact gap count is not the same as a worst-case seed count. It quantifies how much gap information the existing successful seed certificate can leave behind.

## Exact replay

```js

const N=262144,P=[],F=new Uint8Array(3700000);
for(let p=2;p<F.length&&P.length<N+2;p++)if(!F[p]){P.push(p);for(let j=p*p;j<F.length;j+=p)F[j]=1}
const a=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),lo=a.map(x=>x<3?x:x-((x-3)&2)),alt=a.map(x=>+(x>=3));
function run(cut){
const ok=new Uint8Array(5000000).fill(1);for(let p of P)if(p!==2&&p<=cut)for(let j=p+p;j<ok.length;j+=p)ok[j]=0;
const lay=[[3]],ed=[];
for(let i=0;i<N;i++){let W=[],E=[];for(let u of lay[i])for(let b=0;b<=alt[i];b++){let v=u+2*(lo[i]+2*b);if(ok[v]){if(!W.includes(v))W.push(v);E.push([u,v,b]);}}if(!W.length)throw Error("none");lay.push(W);ed.push(E);}
for(let i=N-1;i>=0;i--){ed[i]=ed[i].filter(e=>lay[i+1].includes(e[1]));lay[i]=[...new Set(ed[i].map(e=>e[0]))];}
let last=0,hist={},bubbles=[], terminal=lay[N].length;
for(let i=1;i<=N;i++)if(lay[i].length===1){let w=i-last;if(w>1){bubbles.push([last,i]);hist[w]=(hist[w]??0)+1;}last=i;}
return {cut,hist,bubbles,terminal,last,lay,ed};
}

function price(words,span){
 if(words.length===1)return 0;
 let best=Infinity;
 for(let i=0;i<span;i++){
  let A=words.filter(w=>!(w>>i&1)),B=words.filter(w=>w>>i&1);
  if(A.length&&B.length)best=Math.min(best,1+Math.max(price(A,span),price(B,span)));
 }
 return best;
}
let rows=[];
for(let cut of [47,1021]){
 let {lay,ed,bubbles}=run(cut);let stats={},max=0,adaptive=0,paths={};
 for(const [s,t] of bubbles){let V=[[lay[s][0],0]];for(let j=s;j<t;j++){let Q=[];for(let [u,w] of V)for(let [p,v,b] of ed[j])if(u===p)Q.push([v,w|(b<<(j-s))]);V=Q;}
 let Z=V.map(x=>x[1]);adaptive+=price(Z,t-s);paths[Z.length]=(paths[Z.length]??0)+1;let numMasks=1<<(t-s),best=NaN;
 for(let k=0;k<=t-s&&isNaN(best);k++)for(let m=0;m<numMasks;m++){let v=m,n=0;while(v){n++;v&=v-1}if(n!==k)continue;if(new Set(Z.map(w=>w&m)).size===Z.length){best=k;break;}}
 stats[best]=(stats[best]??0)+1;max+=best;
 } rows.push({cut,terminal:lay[N],max,adaptive,stats,paths});
}
if(rows[0].max!==13956||rows[0].adaptive!==13955||rows[1].max!==883||rows[1].adaptive!==883||rows.some(r=>String(r.terminal)!=='3681151'))throw Error(rows);console.log(rows);
```
