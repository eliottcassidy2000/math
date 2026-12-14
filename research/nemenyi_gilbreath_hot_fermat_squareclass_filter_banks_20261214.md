# One integer-square test for the hot-label census: fixed wheel versus unrestricted primes

Start from the complete [1,000-rank geometric denominator](https://github.com/eliottcassidy2000/math/blob/b4b3c49e0fed696d43973bbde3128c9db7d7ac6d/research/gilbreath_geometric_rank_clearance_denominator_100million_20261214.md), and its [three-probe actual-fold audit](https://github.com/eliottcassidy2000/math/blob/066629e0c764108a473969451b0e9459789852c9/research/gilbreath_full_history_rank_square_hybrid_3_probe_census_20261214.md). The 906 selected odd semiprimes through 100 million have exactly 2,018 earlier parity-compatible false centers. A square-residue filter must reject all those deficits to make the first surviving center the actual factorization.

**Small moduli.** The fixed bank {5,7,17,19,29,31,64} makes all 906 take exactly **one** full integer-square test. Seven filters are optimal within the odd primes ≤37 plus modulus 64. Using only odd primes ≤37 takes at least nine filters, and the prefix bound 37 is itself necessary if no dyadic filter is used. With modulus 64 and only odd primes ≤29 the optimum is eight. These are costs in residue filters, not integer-square tests: skips still cost residue work.

**Frozen holdout.** With the same seven filters on the next 20 million of actual prime launches, there are 3,426 additional one-short hot labels invisible to the entire 1,000-rank bank. The frozen wheel takes one test in 3,228, two in 187, and three in 11. The 100-million optimum is fitted and fails to preserve its one-test guarantee.

**No bound on prime moduli.** Exactly **three odd prime filters** are necessary and sufficient on the 100-million population if arbitrary prime sizes are allowed. This last assertion is existential; its moduli may be too large to be useful in an implementation. It does not alter the finite holdout above.

## Turn the bad square deficits into a marked XOR code

For a false center c of n let y=c²−n. Use the squarefree support d(y), a vector over F₂ indexed by factor primes. Assign each factor prime a vector of m bits. The condition on each false center is that the XOR over d(y) is nonzero.

If odd prime filters exist, assign each factor prime its nonsquare bit at the filter primes (arbitrarily zero if it equals the filter prime). A zero Legendre symbol never rejects a candidate because zero is a square, so every actual rejection still implies a nonzero XOR. Conversely any feasible bit assignment is realizable by m distinct odd primes, chosen outside the finite factor list. For each bit, choose the desired residue mod 8 to set its value at 2 and keep the prime congruent to 1 mod 4 (use 1 or 5 mod 8). At each odd factor prime choose a nonzero square or nonsquare residue. Quadratic reciprocity, CRT, and the prime number theorem in fixed arithmetic progressions give a filter with every desired bit. True square deficits always pass, including zero.

There are 1,929 distinct squarefree supports. The vertices {0,3,7,19,23,47} form a complete graph of constraints: a pair including 0 corresponds to a singleton support, and every other pair is a two-prime support. Witness deficits, in lexicographic pair order for that vertex list, are
`[1728,30492,684,1472,54332,8400,287337,13524,81216,34048,27209,329,437,14288,17296]`.
Thus two bits fail since six distinct values must fit into four. For three bits, peel off any variable belonging to at most seven remaining constraints. The final core has 44 variables and 419 constraints. The explicit assignment below satisfies every core constraint. The deleted variables can then be restored in reverse order: each restored variable meets at most seven fully determined constraints, each forbidding just one of eight values. This proves sufficiency without finding large filter primes or replaying a heuristic optimization.

The nearby archive pattern is retaining the rejector for each deficit rather than tallying passes globally. A direct carrier is [the marked Petersen–Hamming comparison](https://github.com/eliottcassidy2000/math/commit/785a59499ea6a81f7da8e28a3b7adf8252b91801): singleton and pair constraints become one graph, while higher squarefree supports remain XOR constraints rather than graph edges. The full computation concerns one-short heat with the true successor already paid. It proves neither an all-scale certificate nor Gilbreath.

## Standalone replay

The largest computation can be skipped by calling census only at 100 million. The binary tail check below is exact: once no old or new entry through the candidate frontier exceeds 1, all omitted entries stay binary; any binary old entry needed above that frontier is reconstructed by Lucas parity. The separate semiprime enumeration uses the minimum span to force the cube bound, then tests just the geometrically eligible sites. For clarity the check always certifies the cutoff independently before using a local cone.

```js
function census(N=100000000,K=1000){
 const lim=N+25050,comp=new Uint8Array((lim>>>4)+1),ps=[2];
 const marked=p=>(comp[p>>>4]>>(p>>>1&7))&1;
 for(let p=3;p*p<lim;p+=2)if(!marked(p))for(let j=p*p;j<lim;j+=2*p)comp[j>>>4]|=1<<(j>>>1&7);
 for(let p=3;p<lim;p+=2)if(!marked(p))ps.push(p);
 function upper(x){let a=0,b=ps.length;while(a<b){const m=(a+b)>>1;if(ps[m]<=x)a=m+1;else b=m;}return a;}
 const nd=upper(N),max=ps[nd]-2;let span=Infinity;
 for(let j=0;j+K<nd;j++)span=Math.min(span,ps[j+K]-ps[j]);
 const floor=Math.floor(span/2)+1;if(floor**3<=max)throw Error('cube');
 let old=new Int32Array(512),next=old.slice(),cut=0,maxCut=0;
 for(let i=2;i<nd;i++){
   const k=i-1;next[0]=(ps[i]-ps[i-1])/2;let u=next[0]>1?1:0;
   for(let j=1;j<k&&(j<=cut||next[j-1]>1);j++){
     if(j>=512)throw Error('long cut');
     let v=0;
     if(j<=cut)v=old[j-1];
     else{const a=j-1;for(let s=a;;s=(s-1)&a){v^=((ps[i-1-s]-ps[i-2-s])/2)&1;if(!s)break;}}
     next[j]=Math.abs(next[j-1]-v);if(next[j]>1)u=j+1;
   }
   [old,next]=[next,old];cut=u;maxCut=Math.max(maxCut,u);
 }
 let nGeo=0,rows=[],W=new Int32Array(maxCut+2);
 for(let t=upper(floor-1);ps[t]**2<=max;t++)for(let z=t;ps[t]*ps[z]<=max;z++){
  const q=ps[t],b=ps[z],n=q*b,i=upper(n)-1;
  const rank=Math.min(i-upper(n-2*q),upper(n+2*q-1)-i-2);
  if(rank<K)continue;
  nGeo++;const w=Math.min(W.length,i-1),d=[];let lastHot=-1;
  for(let j=0;j<w;j++)W[j]=(ps[i-j]-ps[i-j-1])/2;
  for(let j=0;j<w;j++){
   d.push(W[0]);if(W[0]>1)lastHot=j;
   for(let v=0;v<w-j-1;v++)W[v]=Math.abs(W[v]-W[v+1]);
  }
  if(lastHot>=maxCut)throw Error('cutoff');d.length=lastHot+1;
  let R=0;for(const x of d)R=Math.max(x,R-x);
  const F=a=>{for(const x of d)a=Math.abs(a-x);return a;};
  if(R===0||F((ps[i+1]-ps[i])/2)>=R||F((n-ps[i])/2)<R)continue;
  let m=Math.ceil(Math.sqrt(n));if((m&1)!==(n%4===1?1:0))m++;
  const A=(q+b)/2;if((A-m)%2||A<m)throw Error('centers');
  const y=[];for(let c=m;c<A;c+=2)y.push(c*c-n);
  rows.push({n,q,b,P:ps[i],rank,y});
 }
 return {nGeo,rows,span,maxCut};
}
const a=census(),rows=a.rows;
if(a.nGeo!==6716||a.span!==7925||a.maxCut!==174||rows.length!==906)throw Error('census');
const deficits=rows.flatMap(x=>x.y);
if(deficits.length!==2018)throw Error('deficits');
function QR(m){
 const q=new Uint8Array(m);
 for(let i=0;i<m;i++)q[i*i%m]=1;
 return q;
}
function minimum(M){
 const Q=M.map(QR), S=deficits.map(y=>Q.reduce((v,q,i)=>v+((!q[y%M[i]])<<i),0));
 let best=Infinity;
 for(let z=0;z<1<<M.length;z++){
  let n=0;
  for(let x=z;x;x&=x-1)n++;
  if(n<best&&S.every(x=>x&z))best=n;
 }
 return best;
}
const small=[3,5,7,11,13,17,19,23,29,31,37];
if(minimum(small)!==9||minimum(small.slice(0,-1))!==Infinity||
   minimum([...small,64])!==7||minimum([...small.slice(0,9),64])!==8)
 throw Error('wheel minima');
const W=[5,7,17,19,29,31,64], sq=W.map(QR);
const tests=y=>1+y.filter(v=>sq.every((q,i)=>q[v%W[i]])).length;
if(rows.some(v=>tests(v.y)!==1))throw Error('wheel witness');

function support(y){
 const a=[];
 for(let p=2;p*p<=y;p+=(p===2?1:2)){
  let b=0;while(y%p===0){y/=p;b^=1;}
  if(b)a.push(p);
 }
 if(y>1)a.push(y);
 return a;
}
const classes=[...new Map(deficits.map(y=>{const a=support(y);return [a.join(','),a];})).values()];
const seen=new Set(classes.map(a=>a.join(',')));
if(classes.length!==1929)throw Error('squareclasses');
const V=[0,3,7,19,23,47];
for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++)
 if(!seen.has([V[i],V[j]].filter(Boolean).join(',')))throw Error('clique');
const core=new Map([[2,5],[3,6],[5,2],[139,5],[59,6],[113,2],[17,5],[353,6],[11,7],[107,4],[193,1],[7,1],[61,1],[137,0],[37,7],[127,0],[31,3],[19,4],[47,3],[179,0],[13,3],[23,2],[191,3],[101,1],[109,3],[71,2],[73,7],[29,1],[97,4],[79,7],[103,5],[83,1],[293,7],[41,2],[67,2],[131,2],[181,0],[157,7],[149,3],[337,4],[89,5],[53,1],[43,7],[397,6]]);
const left=new Set(classes.flat()),stack=[];
let C=classes.slice();
while(left.size>core.size){
 const degree=new Map([...left].map(p=>[p,0]));
 for(const s of C)for(const p of s)degree.set(p,degree.get(p)+1);
 // The committed core was built by the same stable minimum-ID-in-input-order peel.
 const p=[...left].find(x=>degree.get(x)<=7);
 if(p===undefined)throw Error('peel');
 stack.push([p,C.filter(a=>a.includes(p))]);
 C=C.filter(a=>!a.includes(p));left.delete(p);
}
if(C.length!==419||[...left].some(p=>!core.has(p)))throw Error('core');
const xor=a=>a.reduce((x,p)=>x^core.get(p),0);
if(C.some(a=>!xor(a)))throw Error('core colour');
for(const [p,S] of stack.reverse()){
 const bans=new Set(S.map(a=>xor(a.filter(x=>x!==p))));
 let b=0;while(bans.has(b))b++;
 if(b>7)throw Error('restore');
 core.set(p,b);
}
if(classes.some(a=>!xor(a)))throw Error('full colour');

const h=census(120000000), hist=[0,0,0,0,0];
for(const v of h.rows)if(v.P>100000000)hist[tests(v.y)]++;
if(h.nGeo!==32052||h.rows.length!==4332||h.maxCut!==174||
   hist.slice(1,4).join()!=='3228,187,11'||hist[4])throw Error('holdout');
```
