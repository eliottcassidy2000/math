# A mixed instrument does not lower the first-crossover read count

**Exact in the real moment-ambiguity model.** A read is either an individual named bin or the next moment in a consecutive moment prefix for its cohort; totals are free. Allow both types together. At the actual 0-over-1 crossover (cap 33,331), the minimum is still **13 reads**. But the highest-bin read can replace the last moment on *both* sides at once: take the winner's first five moments and its bin 11, and the runner-up's first six moments and its bin 10. This is a genuinely mixed instrument achieving the same count, not a lower cost measured in bits or arithmetic operations.

The [pure moment instrument](https://github.com/eliottcassidy2000/abstract-structures/blob/6a4d60079825d0c0e5cf120345cfcc8d929f2b55/abstract-concepts/gilbreath-frozen-cohorts-all-order-sharp-moment-envelopes.md) uses 6+7 at that cutoff; the [pure named-bin instrument](https://github.com/eliottcassidy2000/math/blob/e0589c543fb74657068636d9651cccbdc8475054/research/heraclitus_gilbreath_frozen_cohorts_exact_named_bin_budgets.md) uses 16. The mixed minimum at each comparison considered separately is:

| Comparison | First cap visible from 359 | Hybrid minimum |
|---|---:|---:|
| 0 over 1 | 33,331 | 13 |
| 0 over 2 | 1,231 | 15 |
| 0 over 3 | 547 | 14 |
| 1 over 2 | 499 | 16 |
| 1 over 3 | 373 | 6 |
| 2 over 3 | 359 | 2 |

The last comparison is already true at the starting observation cutoff 359; no clean continuation is applied there. The table optimizes each comparison separately. A bank covering all six is tested below. It does not allow skipping a low moment in favor of a high one, arbitrary linear combinations, or exploit integrality of unknown histogram masses for the lower bound. The displayed mixed winning bank remains a valid certificate for integer histograms as well.

## Exact method

Enumerate the directly observed bins. Subtract their contributions to the supplied moments and to the clearance score, leaving a moment problem supported only on the unobserved integers. The [moment-curve facet proof](https://github.com/eliottcassidy2000/math/blob/8d92e63c889dba6f3b96c1f3912ab956f7c18897/research/littlewood-gilbreath-all-order-sharp-cohort-moment-envelopes.md) works on this punctured grid without modification. Enumerate its possible support simplices with d+1 nodes, where d is the number of supplied moments; keep those with the proper interpolation-product sign on the remaining grid and nonnegative Lagrange masses. One endpoint of each sign is attained, so lower and upper clearance are exact over real laws. If d is one less than the remaining support size, the missing bin masses are already determined. The best lower and upper envelopes can be optimized separately at each read count, since the two cohorts' unknown laws are not coupled. This is a different instrument from the [three-moment fixed-prefix crossover](https://github.com/eliottcassidy2000/math/blob/a6ff2e8fb5104950235e561c706ae46322fcf13c/research/gilbreath-frozen-cohorts-sharp-third-moment-crossovers.md).

## Replay

Cohort weights, subset inversion and the clean-tail recurrence reuse the pinned earlier replay. The mask-plus-prefix optimization and mixed witness below are exact integer arithmetic after clearing denominators.

```js
const U=[338,344,345,347,348,350,354,357,359,362,363];
const frozen=[[0,48550776],[1,1289040],[32,11634408],[33,225360],[256,2427384],[288,764856],[512,7704984],[513,201840],[544,763032],[768,512136],[800,78504]];
const E=[0,30,62,99,137,167,215,245,275,305,335,365], P=[];
for(let p=2;p<=33331;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
const pc=n=>{let v=0;while(n){n&=n-1;v++;}return v;};
const full=(1<<U.length)-1;
const aOf=p=>p-new Set(E.map(x=>x%p)).size;
const legal=p=>U.reduce((m,u,i)=>m|((E.some(e=>(u-e)%p===0)?0:1)<<i),0);
let A=Array(full+1).fill(1n);
for(let p of P)if(p>223&&p<=359){
 const a=aOf(p),b=legal(p);
 A=A.map((v,s)=>v*BigInt(a-pc(s&b)));
}
const W=Array.from({length:4},()=>Array(U.length+1).fill(0n));
for(const [cleared,wt] of frozen){
 const m=full^cleared,Z=A.slice();
 for(let b=1;b<=full;b<<=1)if(b&m)
   for(let s=m;;s=(s-1)&m){if(!(s&b))Z[s]-=Z[s|b];if(!s)break;}
 for(let s=m;;s=(s-1)&m){W[pc(cleared)][pc(s)]+=BigInt(wt)*Z[s];if(!s)break;}
}

const gg=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a;};
const lcm=(a,b)=>a/gg(a,b)*b;
function optimize(g,upper,H){
 const n=12-g,full=(1<<n)-1,w=W[g].slice(0,n);
 const sets=Array.from({length:1<<n},(_,m)=>Array.from({length:n},(_,j)=>j).filter(j=>m>>j&1)),mom=new Map();
 function kernel(S){
  const key=S.join();if(mom.has(key))return mom.get(key);
  const D=S.map(x=>S.reduce((a,y)=>x===y?a:a*BigInt(x-y),1n));
  const Q=D.reduce((a,b)=>lcm(a,b<0n?-b:b),1n);
  const R=S.map((x,i)=>Array.from({length:n},(_,j)=>S.reduce((a,y)=>x===y?a:a*BigInt(j-y),Q/D[i])));
  const z={Q,R};mom.set(key,z);return z;
 }
 const best=[];
 for(let known=0;known<=full;known++){
  const rem=full^known,Z=sets[rem];
  const b=sets[known].length, base=sets[known].reduce((z,j)=>z+w[j]*H[j],0n);
  if(!Z.length)continue;
  const exact={N:base+Z.reduce((z,j)=>z+w[j]*H[j],0n),Q:1n};
  function put(v,d){
   const k=b+d,prior=best[k],cmp=prior?v.N*prior.Q-prior.N*v.Q:0n;
   if(!prior||(upper?cmp<0n:cmp>0n))best[k]={...v,known,d};
  }
  put(exact,Z.length-1);
  const done=new Set;
  for(let mask=rem;mask;mask=(mask-1)&rem){
   const S=sets[mask],d=S.length-1;
   if(d===Z.length-1||done.has(d))continue;
   if(Z.some(j=>{const z=S.reduce((v,k)=>v*(j-k),(-1)**S.length);return upper?z>0:z<0;}))continue;
   const {Q,R}=kernel(S),a=R.map(C=>Z.reduce((z,j)=>z+C[j]*w[j],0n));
   if(a.some(v=>v<0n))continue;
   if(a.reduce((z,x)=>z+x,0n)!==Q*Z.reduce((z,j)=>z+w[j],0n))throw Error("total");
   const y={N:base*Q+S.reduce((z,j,i)=>z+H[j]*a[i],0n),Q};
   put(y,d);done.add(d);
  }
  if(done.size!==Z.length-1)throw Error("missing support");
 }
 return best;
}

const pairs=[[0,1,33331],[0,2,1231],[0,3,547],[1,2,499],[1,3,373],[2,3,359]];
const HH=Array(12).fill(0n);HH[0]=1n;const cuts=new Map([[359,HH.slice()]]);
for(const p of P)if(p>359){for(let j=11;j>=0;j--)HH[j]=BigInt(p-12-j)*HH[j]+(j?BigInt(j)*HH[j-1]:0n);if(pairs.some(P=>P[2]===p))cuts.set(p,HH.slice());}
const best=[];
for(const [a,b,p] of pairs){
 const L=optimize(a,false,cuts.get(p)),U=optimize(b,true,cuts.get(p));let X=[];
 for(let i=0;i<L.length;i++)for(let j=0;j<U.length;j++)if(L[i]&&U[j]&&L[i].N*U[j].Q>U[j].N*L[i].Q)X.push([i+j,i,j,L[i].known,L[i].d,U[j].known,U[j].d]);
 X.sort((a,b)=>a[0]-b[0]);best.push([a,b,p,...X[0]]);
}

if(best.map(x=>x[3]).join()!=="13,15,14,16,6,2")throw Error("mixed minima");
const L=optimize(0,false,cuts.get(33331)),U1=optimize(1,true,cuts.get(33331));
// For this explicit mixed witness, force the named top bin and budget.
function forceBin(g,upper,H){
 const n=12-g,full=(1<<n)-1,w=W[g].slice(0,n);
 const sets=Array.from({length:1<<n},(_,m)=>Array.from({length:n},(_,j)=>j).filter(j=>m>>j&1)),mom=new Map();
 function kernel(S){
  const key=S.join();if(mom.has(key))return mom.get(key);
  const D=S.map(x=>S.reduce((a,y)=>x===y?a:a*BigInt(x-y),1n));
  const Q=D.reduce((a,b)=>lcm(a,b<0n?-b:b),1n);
  const R=S.map((x,i)=>Array.from({length:n},(_,j)=>S.reduce((a,y)=>x===y?a:a*BigInt(j-y),Q/D[i])));
  const z={Q,R};mom.set(key,z);return z;
 }
 const best=[];
 for(let known=0;known<=full;known++){
  if(known!==(1<<(n-1)))continue;const rem=full^known,Z=sets[rem];
  const b=sets[known].length, base=sets[known].reduce((z,j)=>z+w[j]*H[j],0n);
  if(!Z.length)continue;
  const exact={N:base+Z.reduce((z,j)=>z+w[j]*H[j],0n),Q:1n};
  function put(v,d){
   const k=b+d,prior=best[k],cmp=prior?v.N*prior.Q-prior.N*v.Q:0n;
   if(!prior||(upper?cmp<0n:cmp>0n))best[k]={...v,known,d};
  }
  put(exact,Z.length-1);
  const done=new Set;
  for(let mask=rem;mask;mask=(mask-1)&rem){
   const S=sets[mask],d=S.length-1;
   if(d===Z.length-1||done.has(d))continue;
   if(Z.some(j=>{const z=S.reduce((v,k)=>v*(j-k),(-1)**S.length);return upper?z>0:z<0;}))continue;
   const {Q,R}=kernel(S),a=R.map(C=>Z.reduce((z,j)=>z+C[j]*w[j],0n));
   if(a.some(v=>v<0n))continue;
   if(a.reduce((z,x)=>z+x,0n)!==Q*Z.reduce((z,j)=>z+w[j],0n))throw Error("total");
   const y={N:base*Q+S.reduce((z,j,i)=>z+H[j]*a[i],0n),Q};
   put(y,d);done.add(d);
  }
  if(done.size!==Z.length-1)throw Error("missing support");
 }
 return best;
}

const T=forceBin(0,false,cuts.get(33331))[6],S=forceBin(1,true,cuts.get(33331))[7];
if(T.d!==5||S.d!==6||T.N*S.Q<=S.N*T.Q)throw Error("top-bin substitution");
```

This comparison certifies completion counts for finite divisor wheels, not the frequency of consecutive prime packets.

## Simultaneous bank: still 35 reads

Against the fully known opposite cohorts, the per-cohort minimum budgets are (8,10,9,7); this necessary screen costs 34 in total. **No combination at 34 works** once both sides' uncertainty is applied. An exact simultaneous bank at 35 is the known pure-moment allocation (8,10,9,8). Mixing the two types of reads does not lower that total in the stated real-ambiguity model.

To replay, append this second snippet to the first one. For each cohort, a mask-plus-prefix determines a single lower and upper law shared by all six cutoffs. Test against exact opponents before performing the joint search. Once all unknown masses are determined, the code keeps one representative of that full-information budget, since all such menus give identical bounds.

```js
function allmenus(g){
 const n=12-g,full=(1<<n)-1,w=W[g].slice(0,n);
 const sets=Array.from({length:1<<n},(_,m)=>Array.from({length:n},(_,j)=>j).filter(j=>m>>j&1)),cache=new Map();
 const F=[...cuts], val=A=>F.map(([p,H])=>A.reduce((z,[j,a])=>z+H[j]*a,0n));
 function kernel(S){
  const key=S.join();if(cache.has(key))return cache.get(key);
  const D=S.map(x=>S.reduce((a,y)=>x===y?a:a*BigInt(x-y),1n));
  const Q=D.reduce((a,b)=>lcm(a,b<0n?-b:b),1n);
  const R=S.map((x,i)=>Array.from({length:n},(_,j)=>S.reduce((a,y)=>x===y?a:a*BigInt(j-y),Q/D[i])));
  const z={Q,R};cache.set(key,z);return z;
 }
 const menu=[];
 const trueV=val(w.map((x,j)=>[j,x]));
 for(let B=0;B<=full;B++){
  const rem=full^B,Z=sets[rem],b=sets[B].length;
  if(!Z.length)continue;
  const base=val(sets[B].map(j=>[j,w[j]]));
  if(!B)menu.push({B,d:n-1,k:n-1,L:{V:trueV,Q:1n},U:{V:trueV,Q:1n}});
  const out=[new Map,new Map];
  for(let mask=rem;mask;mask=(mask-1)&rem){
   const S=sets[mask],d=S.length-1;
   if(d===Z.length-1||out.every(M=>M.has(d)))continue;
   const prod=Z.map(j=>S.reduce((v,k)=>v*(j-k),(-1)**S.length));
   const dr=[prod.every(x=>x>=0),prod.every(x=>x<=0)];
   if(!dr.some((p,z)=>p&&!out[z].has(d)))continue;
   const {Q,R}=kernel(S),a=R.map(C=>Z.reduce((z,j)=>z+C[j]*w[j],0n));
   if(a.some(v=>v<0n))continue;
   const V=val(S.map((j,i)=>[j,a[i]])).map((z,i)=>z+base[i]*Q);
   for(let z=0;z<2;z++)if(dr[z]&&!out[z].has(d))out[z].set(d,{V,Q});
  }
  for(let d=0;d<Z.length-1;d++){if(out.some(M=>!M.has(d)))throw Error("missing envelope");
    menu.push({B,d,k:b+d,L:out[0].get(d),U:out[1].get(d)});}
 }
 return {menu,trueV};
}
const C=W.map((_,g)=>allmenus(g));const M=new Map([...cuts.keys()].map((p,i)=>[p,i]));
const ahead=(L,U,p)=>L.V[M.get(p)]*U.Q>U.V[M.get(p)]*L.Q;
const valid=C.map(({menu},g)=>menu.filter(x=>pairs.every(([a,b,p])=>
 a===g?ahead(x.L,{V:C[b].trueV,Q:1n},p):b===g?ahead({V:C[a].trueV,Q:1n},x.U,p):true)).sort((a,b)=>a.k-b.k));
const min=valid.map(x=>x[0].k), cap=36;
let bst=cap,win=null,selected=[];
function choose(g,sum){
 if(g===4){if(sum<bst){bst=sum;win=selected.slice();}return;}
 for(const X of valid[g]){
  if(sum+X.k+min.slice(g+1).reduce((a,b)=>a+b,0)>=bst)break;
  if(!pairs.every(([a,b,p])=>b!==g||ahead(selected[a].L,X.U,p)))continue;
  selected[g]=X;choose(g+1,sum+X.k);
 }
}
choose(0,0);
if(min.join()!=="8,10,9,7"||bst!==35||win.map(x=>x.k).join()!=="8,10,9,8")throw Error("simultaneous");
```
