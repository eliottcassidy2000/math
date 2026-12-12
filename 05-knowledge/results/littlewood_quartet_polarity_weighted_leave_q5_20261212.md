# A weighted obstruction to the smallest polarity leave at q=5

The [orthogonal polarity construction](https://github.com/eliottcassidy2000/math/commit/2be280d763a67ffe6570aaedb49437ec5f461f16) uses the nonanchor pairs of projective points as comparisons. A guard is a pentagon in the anchor graph; its five diagonals form one packable hyperedge. In the standard [Erdős–Rényi polarity graph](https://mathweb.ucsd.edu/~mtait/polaritysubgraphs.pdf#page=2), a projective point is absolute if it is orthogonal to itself. [Gauss's conic count](https://github.com/eliottcassidy2000/math/commit/f9ca4342a8fa02999d1943cb1ad4eb0272b9dca5) forces at least 15 unmatched comparisons at q=5, with equality possible only for the conic clique. Although 375−15 is divisible by five, this leave cannot occur.

## A weight conserved by every pentagon

Use 31 points [1,a,b], [0,1,a], [0,0,1] in this order, lexicographically within each chart, over F_5. Take the dot product. Sort comparison classes by their first pair in lexicographic order, taking orbits under the permutations given by all reflections in nonisotropic vectors. The following is a finite incidence census; the replay enumerates the guards by closing the forced two-edge path for each diagonal.

| Class sizes | 60 | 60 | 60 | 60 | 30 | 60 | 30 | 15 | Number of guards |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A | 2 | 0 | 2 | 0 | 0 | 0 | 1 | 0 | 60 |
| B | 1 | 1 | 0 | 1 | 1 | 1 | 0 | 0 | 120 |
| C | 0 | 2 | 0 | 2 | 0 | 0 | 0 | 1 | 60 |
| D | 0 | 0 | 2 | 1 | 0 | 2 | 0 | 0 | 60 |
| E | 0 | 0 | 0 | 0 | 0 | 0 | 5 | 0 | 12 |
| Weight per comparison | 3 | 0 | 5 | 10 | 7 | 0 | 4 | 0 | |

Every guard has weight 20, and all 375 comparisons have weight 1410. Thus even a fractional packing with capacity one per comparison has size at most 70.5, whereas packing the 360 nonconic comparisons would take 72 guards. An integral packing leaves at least 25 comparisons by this weight inequality alone. The obstruction is global: the conic leave has zero weight, so balancing the incidence and common-neighbor budgets separately at every point cannot see it.

## What removing the conic clique does at general odd q

The residual guard hypergraph has the following exact degrees. Start with Gauss's full degrees q when the unique center is absolute and q−1 otherwise. If both endpoints are nonabsolute and the center w is absolute, each endpoint has exactly one other absolute neighbor: its polar line is a secant through w (the tangent at w is w's polar, and its normal is w itself). Each other absolute neighbor gives one guard to discard, by choosing it as the next point on that side and completing the path using the unique common orthogonal point. The two discarded guards are distinct because the two possible slots are adjacent. With both endpoints and center nonabsolute, a guard cannot have two absolute points, since the remaining slots are adjacent.

If one endpoint is absolute, the center and the next point on the absolute endpoint's other side are nonabsolute. A second absolute point must be an absolute neighbor of the nonabsolute endpoint; each such neighbor gives one guard, closing across the unique center of the two absolute points. No triangle contains an absolute point, so the closure cannot reuse the original center. The nonabsolute endpoint has either zero or two absolute neighbors according as its polar line misses or crosses the conic. Thus the residual degrees are q−3 on absolute-to-secant-endpoint comparisons, q−2 on nonabsolute comparisons centered at an absolute point, and q−1 elsewhere. Each of the first two classes has q(q²−1)/2 comparisons. For the first count, there are C(q+1,2) secants, each determining a distinct polar point, and each such point has q−1 nonadjacent absolute points. For the second, each of the q+1 tangents contributes C(q,2) endpoint pairs.

The weight obstruction above is a q=5 result; it is not a claim about the true unrestricted quartet read count or about a perfect packing at other q.

## Integral check and replay

The branch check below excludes a 69-guard packing, so the integral leave is at least **35**. This is an upper bound on the packing size, not an exact maximum. A proposed 69-guard packing may leave at most 1410−20·69=30 weight. At each node, comparisons with no remaining incident guard must be left out, so the sum of their weights already spends part of this budget. For any other positive-weight comparison, the branches are to cover it with one of its available guards or explicitly leave it out. The latter decision rules out every guard containing that comparison and charges its weight exactly once. If no positive-weight comparison can still be covered, no guard can be added, since every guard has positive weight. The replay reports whether the run was cut off; a cutoff is not a certificate.

```js
function chart(q){
 const V=[];for(let a=0;a<q;a++)for(let b=0;b<q;b++)V.push([1,a,b]);for(let a=0;a<q;a++)V.push([0,1,a]);V.push([0,0,1]);
 const n=V.length,d=(u,v)=>u.reduce((s,x,i)=>s+x*v[i],0)%q, a=V.map(u=>V.map(v=>!d(u,v))), A=a.map((r,i)=>r.flatMap((x,j)=>x&&i!==j?[j]:[])), abs=a.map((r,i)=>r[i]);
 const edges=[], idx=Array.from({length:n},()=>new Int32Array(n).fill(-1)), center=[];
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)if(!a[u][v]){idx[u][v]=idx[v][u]=edges.length;edges.push([u,v]);center.push(A[u].find(w=>a[v][w]));}
 const C=new Map;
 for(let i=0;i<edges.length;i++){const [u,v]=edges[i],w=center[i];for(const x of A[u])if(x!==w) for(const y of A[v])if(y!==w&&y!==x&&a[x][y]){
  const P=[u,w,v,y,x], E=P.map((z,j)=>idx[z][P[(j+2)%5]]).sort((a,b)=>a-b);
  if(E[0]>=0)C.set(E.join(),E);
 }}
 const H=[...C.values()], I=edges.map(()=>[]);
 H.forEach((e,i)=>e.forEach(v=>I[v].push(i))); const hist=Object.create(null); I.forEach(i=>hist[i.length]=(hist[i.length]||0)+1);return {n,edges,center,H,I,hist};
}

function orbits(q,t){const V=[];for(let a=0;a<q;a++)for(let b=0;b<q;b++)V.push([1,a,b]);for(let a=0;a<q;a++)V.push([0,1,a]);V.push([0,0,1]);
const mod=x=>(x%q+q)%q, d=(u,v)=>mod(u.reduce((s,x,i)=>s+x*v[i],0)), id=new Map(V.map((v,i)=>[v.join(),i])), EI=new Map(t.edges.map(([a,b],i)=>[a*t.n+b,i])), inv=x=>{for(let i=1;i<q;i++)if(mod(i*x)===1)return i;};
const W=V.filter(v=>d(v,v)).map(v=>V.map(w=>{const h=mod(2*d(v,w)*inv(d(v,v))), x=w.map((z,j)=>mod(z-h*v[j]));return id.get(x.map(z=>mod(z*inv(x.find(y=>y)))).join());}));
const orb=new Int32Array(t.edges.length).fill(-1), sz=[];
for(let i=0;i<orb.length;i++)if(orb[i]<0){let Q=[i],k=sz.length;orb[i]=k;for(let j=0;j<Q.length;j++)for(const g of W){let [a,b]=t.edges[Q[j]].map(x=>g[x]);let z=EI.get(Math.min(a,b)*t.n+Math.max(a,b));if(orb[z]<0){Q.push(z);orb[z]=k;}}sz.push(Q.length);}
const signatures={};for(const e of t.H){let a=Array(sz.length).fill(0);for(const x of e)a[orb[x]]++;signatures[a.join()]=(signatures[a.join()]||0)+1;}return {sz,signatures,orb:[...orb]};}
undefined
function decide(t,r,target){
 const {edges,H,I}=t,n=edges.length,cov=new Uint8Array(n),cnt=Int32Array.from(I.map(x=>x.length)),blocked=new Uint8Array(H.length),stack=[];
 const w=r.orb.map(o=>[3,0,5,10,7,0,4,0][o]);let calls=0,aborted=false;
 function set(i){cov[i]=1;for(const j of I[i])if(!blocked[j]++)for(const z of H[j])cnt[z]--;}
 function unset(i){cov[i]=0;for(const j of I[i])if(!--blocked[j])for(const z of H[j])cnt[z]++;}
 function rec(k){
  if(++calls>1e6){aborted=true;return false;}
  if(stack.length===target)return true;
  let v=-1,p=Infinity,free=k;
  for(let i=0;i<n;i++)if(!cov[i]&&w[i]&&!cnt[i]){free-=w[i];if(free<0)return false;}
  for(let i=0;i<n;i++)if(!cov[i]&&w[i]&&cnt[i]){
   const a=cnt[i]+(w[i]<=free?0.5:0)-w[i]/100;if(a<p){v=i;p=a;}
  }
  if(v<0)return false;
  for(const h of I[v])if(!blocked[h]){
   for(const i of H[h])set(i);stack.push(h);if(rec(k))return true;stack.pop();for(const i of H[h])unset(i);
   if(aborted)return false;
  }
  if(w[v]<=free){set(v);if(rec(k-w[v]))return true;unset(v);}
  return false;
 }
 const ans=rec(1410-20*target);return {target,ans,aborted,calls};
}
const t=chart(5),r=orbits(5,t);
console.log(r.sz,r.signatures);
const weight=[3,0,5,10,7,0,4,0],w=r.orb.map(o=>weight[o]);
if(t.edges.length!==375||t.H.length!==312||w.reduce((a,b)=>a+b,0)!==1410||t.H.some(e=>e.reduce((s,i)=>s+w[i],0)!==20))throw Error("census");
const res=decide(t,r,69);
console.log(res); // target 69, ans false, aborted false, calls 810060
if(res.ans||res.aborted)throw Error("69 not excluded");
```

## Follow-up: exact fractional optimum and a 40-comparison integral leave

The fractional upper bound **70.5** is attained. Give the five guard types A through E total weights (15, 30, 7.5, 15, 3), spread uniformly within each type. Each type is invariant under the reflections, and each comparison class is a reflection orbit, so the load is constant within each comparison class. Multiplying by the incidence rows above gives total class loads (60, 45, 60, 60, 30, 60, 30, 7.5), each at most its class size. This matches the upper certificate.

For the integral bound, take a, b, c, d, e to be the selected counts of the five types. If b is zero, the class capacities give a+d<=30, 2c+d<=60, and a+5e<=30. Hence the total is at most 36+(4/5)a+d/2 <= 51+(3/10)a <=60. Thus for a 68-guard packing there must be a type-B guard. The reflections act transitively on all 120 of them, so one fixed literal guard may be required without loss. The same weighted branching, now with a 50-weight leave budget and that fixed guard, excludes 68 after exactly 5,567,882 nodes. Therefore the actual integral leave is at least **40**; attainability is not asserted.

Append the following to the earlier replay (it uses its `t` and `r`).
```js
function transitiveB(t,r){
 const {n,edges,H}=t,q=5,V=[];
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)V.push([1,a,b]);
 for(let a=0;a<q;a++)V.push([0,1,a]);V.push([0,0,1]);
 const mod=x=>(x%q+q)%q, d=(u,v)=>mod(u.reduce((s,x,i)=>s+x*v[i],0));
 const inv=[0,1,3,2,4], id=new Map(V.map((v,i)=>[v.join(),i]));
 const G=V.filter(v=>d(v,v)).map(v=>V.map(w=>{
  const h=mod(2*d(v,w)*inv[d(v,v)]),x=w.map((z,j)=>mod(z-h*v[j]));
  return id.get(x.map(z=>mod(z*inv[x.find(Boolean)])).join());
 }));
 const ix=new Map(edges.map(([a,b],i)=>[a*n+b,i]));
 const hx=new Map(H.map((e,i)=>[e.join(),i]));
 const B=H.map((e,i)=>[e,i]).filter(([e])=>{
  const s=Array(8).fill(0);for(const j of e)s[r.orb[j]]++;
  return s.join()==="1,1,0,1,1,1,0,0";
 }).map(([,i])=>i);
 const orbit=new Set([B[0]]), Bset=new Set(B);
 for(const i of orbit)for(const g of G){
  const E=H[i].map(x=>{const [a,b]=edges[x].map(y=>g[y]);return ix.get(Math.min(a,b)*n+Math.max(a,b));}).sort((a,b)=>a-b);
  const j=hx.get(E.join());if(!Bset.has(j))throw Error("not type B");orbit.add(j);
 }
 if(orbit.size!==120||B.length!==120||B[0]!==1)throw Error("orbit check");
 return B[0];
}
function fixedSearch(t,r,target,fix){
 const {H,I}=t,n=I.length,w=r.orb.map(o=>[3,0,5,10,7,0,4,0][o]);
 const done=new Uint8Array(n),deg=Int32Array.from(I.map(x=>x.length)),bad=new Uint8Array(H.length),stack=[];
 let nodes=0;
 function mark(i,delta) {
  done[i]+=delta;
  for(const h of I[i]){const old=bad[h];bad[h]+=delta;
   if(!old||!bad[h])for(const v of H[h])deg[v]-=delta;
  }
 }
 function go(budget){
  if(++nodes>6e6)throw Error("cutoff");
  if(stack.length===target)return true;
  let i=-1,score=Infinity,spare=budget;
  for(let j=0;j<n;j++)if(w[j]&&!done[j]&&!deg[j]){spare-=w[j];if(spare<0)return false;}
  for(let j=0;j<n;j++)if(w[j]&&!done[j]&&deg[j]){
   const s=100*deg[j]+50*(w[j]<=spare)-w[j];if(s<score){score=s;i=j;}
  }
  if(i<0)return false;
  for(const h of I[i])if(!bad[h]){
   for(const j of H[h])mark(j,1);stack.push(h);if(go(budget))return true;
   stack.pop();for(const j of H[h])mark(j,-1);
  }
  if(w[i]<=spare){mark(i,1);if(go(budget-w[i]))return true;mark(i,-1);}
  return false;
 }
 for(const j of H[fix])mark(j,1);stack.push(fix);
 return {yes:go(1410-20*target),nodes,stack};
}
const stronger=fixedSearch(t,r,68,transitiveB(t,r));
if(stronger.yes||stronger.nodes!==5567882)throw Error(JSON.stringify(stronger));
console.log(stronger);
```
