# Exact sparse spectrum and critical group for the thirds cancellation graph

In the generic mixed-plane model, [Fermat's eight-block decomposition](https://github.com/eliottcassidy2000/math/commit/6353050ca1fa4ee2b5fe8d42ec59ee351fcf869b) removes four complete bipartite pieces, leaving 32 isomorphic 432-vertex components. Their exact spectrum has only eleven integer values. For one component it is:

| Adjacency eigenvalue | Multiplicity at each sign |
|---:|---:|
| ±147 | 1 |
| ±21 | 11 |
| ±12 | 20 |
| ±6 | 60 |
| ±3 | 28 |
| 0 | 192 |

The full 13,824-vertex cancellation graph is recovered spectrally as follows: take 32 copies of this table and replace one +147, three −21, and four +21 by 1875 once, 1707 three times, and −1707 four times. The paired block has no residual contacts, so on the eight-dimensional block-constant space the residual quotient is 21(J−P), and the full graph has quotient 21J+1707P. Here P exchanges each of the four paired blocks. Thus the full cancellation graph has nullity **6,144** and rank **7,680**, agreeing with [Fermat's independent full-matrix calculation](https://github.com/eliottcassidy2000/math/commit/971f9994ba5854dbe09728e15de906c40c22f62f). The sparse component alone has normalized second-largest absolute eigenvalue 1/7 after leaving out the two bipartite trivial eigenvalues.

## Exact critical group of a sparse component

This is the reduced Laplacian of the **432-vertex sparse component**, not the incidence lattice of a mixed-plane chart or the full cancellation graph. The nonunit p-primary factors are:

| Prime | Valuation : multiplicity |
|---|---|
| 2 | 1:5, 4:6, 5:24, 8:4 |
| 3 | 1:56, 2:38, 3:37, 4:59, 5:14, 6:3 |
| 5 | 1:20, 2:28 |
| 7 | 1:22, 2:193 |
| 17 | 1:60 |
| 47 | 1:60 |
| 53 | 1:20 |

In particular the odd factors at 47 and 53 occur even though the original mixed-plane signed incidence has only a binary obstruction. They arise here from the sparse Laplacian eigenvalues 141 and 159. By the matrix-tree theorem the group order is
```
2^181 · 3^567 · 5^76 · 7^408 · 17^60 · 47^60 · 53^20 .
```

## Certificates

Construct the residual component by transporting the verified 147-neighbor root list under the signed-coordinate and right-translation action. The full vertex action is transitive and preserves residual components, so maps between vertices of this component restrict to automorphisms of it. Apply the product of the eleven distinct linear factors in the spectrum table to a root delta: the exact result is zero. Transitivity then gives the matrix annihilator. Omitting one factor and dividing the root diagonal by the corresponding product of eigenvalue differences gives the diagonal of that spectral projector. Multiply by 432 to read the multiplicity.

The nonzero Laplacian bands are 147 minus the listed adjacency eigenvalues (excluding +147). Their product divided by 432 gives the tree order and precludes all other primes. At each of the seven primes, eliminate the reduced Laplacian modulo a sufficiently large prime power. Clear the column of each unit pivot by row subtraction, discard that row and column, and divide the remaining submatrix by p only after exhausting the unit pivots. The number of pivots at pass i counts valuation i. All 431 pivots are recovered and their weighted sum equals the tree valuation separately at each prime. This uses no numerical spectral rank or Smith inference from eigenvalues alone.

Three archive cues: [the odd-graph two-color tree law](https://github.com/eliottcassidy2000/math/commit/189e6f5839cb8107664cbf4ed1cb8e9a70351ea4) suggested closing the tree product after the small spectral read, [the Sylow–line Smith obstruction](https://github.com/eliottcassidy2000/math/commit/8b7c4a4245857db06ef0b75b314e2a7bc6c83397) suggested using the exact modular pivots separately from the Gram bands, and [the tetrahedral Frobenius class twists](https://github.com/eliottcassidy2000/math/commit/5a3594388516d8f55f4b3f5deccc467e02fff440) suggested keeping the sign of the return rather than reading squares alone. This is arithmetic of a finite graph, not an absolute shtuka.

## Standalone JavaScript replay

```js
function component(){
const P=[[0,1,2],[1,0,2],[0,2,1],[2,1,0],[1,2,0],[2,0,1]];
const perm=(p,mask)=>p.map((v,i)=>(v+1)*((mask>>i&1)?-1:1));
const G=P.flatMap(p=>Array.from({length:8},(_,s)=>perm(p,s)));
const key=g=>g.join(","), ids=new Map(G.map((g,i)=>[key(g),i]));
const mul=(g,h)=>h.map(v=>Math.sign(v)*g[Math.abs(v)-1]);
const det=g=>g.reduce((d,v,i)=>{for(let j=0;j<i;j++)if(Math.abs(g[j])>Math.abs(v))d=-d;return d*Math.sign(v);},1);
const e=G[0],a=[2,1,3],b=[1,3,2],c=[3,2,1],ab=mul(a,b),ba=mul(b,a);
const refl=G.filter(g=>det(g)===-1&&key(mul(g,g))===key(e)&&((g.reduce((z,v,i)=>z+(Math.abs(v)===i+1?Math.sign(v):0),0)===1)||key(g)==="-1,-2,-3"));
const ev=G.filter(g=>det(g)===1);const odd=G.filter(g=>det(g)===-1);
const support=[e,ba,a,c,e,ab,b,c].map((g,i)=>ids.get(key(g))+(i>=4?48:0));const y=Array.from({length:96},(_,i)=>+support.includes(i));
const A=[];for(let ri=0;ri<refl.length;ri++){const r=refl[ri];
 for(const g of ev)for(const h of ev)A.push({ri,r,g,h,idx:[ids.get(key(g)),ids.get(key(mul(r,g))),48+ids.get(key(h)),48+ids.get(key(mul(r,h)))]});
}
const face=A.filter(v=>v.idx.every(i=>y[i]));
const inv=g=>G.find(h=>key(mul(g,h))===key(e));
const invs=G.map(inv),table=G.map((u,i)=>G.map(v=>ids.get(key(mul(v,invs[i])))));
const rel=(u,v)=>table[ids.get(key(u))][ids.get(key(v))];
const allowed=new Set(refl.map(r=>ids.get(key(r))));
const pr=(x)=>{const A=x.slice(0,48),B=x.slice(48);
 function f(d){
   const l=[],r=[];for(let i=0;i<48;i++)for(let j=0;j<d[i];j++)(det(G[i])===1?l:r).push(G[i]);
   const S=new Set;
   function rec(j, _r, w){if(j===l.length){S.add(w.sort((a,b)=>a-b).join(","));return;}
     for(let k=0;k<_r.length;k++){const i=rel(l[j],_r[k]);if(allowed.has(i))rec(j+1,_r.filter((_,k2)=>k!==k2),[...w,i]);}
   }rec(0,r,[]);return S;
 }
 const s=f(A),t=f(B);return [...s].find(x=>t.has(x))??null;
};

function H(r,s,g,h){const t=mul(mul(r,s),r);return [e,mul(s,r),r,t].map(x=>ids.get(key(mul(x,g)))).concat([e,mul(r,s),s,t].map(x=>48+ids.get(key(mul(x,h))))).sort((x,y)=>x-y);}
const holes=new Map;const same=(a,b)=>key(a)===key(b);
for(const r of refl)for(const s of refl){if(same(r,s)||!same(mul(mul(r,s),r),mul(mul(s,r),s)))continue;
 const triple=[r,s,mul(mul(r,s),r)].map(x=>ids.get(key(x))).sort((a,b)=>a-b).join(",");
 for(const g of G)for(const h of G){const q=H(r,s,g,h);if(!holes.has(q.join(",")))holes.set(q.join(","),{q,triple,singles:[r,s].map(x=>ids.get(key(x))),g,h});}
}
const ref=holes.get(support.slice().sort((x,y)=>x-y).join(","));
const can=[],no=[];
for(const w of holes.values()){
 const d=y.slice();for(const i of w.q)d[i]++;
 const prof=pr(d);
 const gate=(s,l)=>s.filter(x=>x>=l&&x<l+48);
 const overlap=[0,48].map(l=>gate(w.q,l).filter(x=>y[x]).length);
 const k=[w.triple===ref.triple?1:0,...overlap, w.singles[0]===ref.singles[0]?1:0,w.singles[1]===ref.singles[1]?1:0].join(",");
 (prof===null?no:can).push({w,prof,k});
}
const code=q=>{const l=q.filter(z=>z<48).sort((a,b)=>a-b),r=q.filter(z=>z>=48).sort((a,b)=>a-b);
 return [...l,...r.map(z=>z-48)].reduce((v,c)=>64*v+c,0);
};
const cachedG=new Map;
function mark(w){const v=w.triple.split(",").map(Number), x=w.singles[0],y=w.singles[1],z=v.find(t=>t!==x&&t!==y);
 return [w.triple, (x>y)+(x>z)+(y>z)&1].join("|");}
const rholes=can.filter(({w})=>!(w.triple===ref.triple&&mark(w)!==mark(ref)));
const rho=g=>g.filter(v=>v<0).length%2;
const dirs=[[1,1,1],[1,1,-1],[1,-1,1],[1,-1,-1]];
const dv=(u,v)=>{const w=[0,0,0];for(let i=0;i<3;i++)w[Math.abs(u[i])-1]=Math.sign(u[i])*v[i];return w;};
const sameLine=(a,b)=>a.every((x,i)=>x===b[i])||a.every((x,i)=>x===-b[i]);
function target(w){const t=w.triple.split(",").map(i=>G[+i]);return dirs.find(v=>t.every(g=>sameLine(dv(g,v),v)));}
function labelR(w){const t=target(w),u=dirs.findIndex(v=>sameLine(dv(inv(w.g),t),v)),v=dirs.findIndex(v=>sameLine(dv(inv(w.h),t),v));
 return [u,v,rho(w.g)^rho(w.h)].join(",");}
const countsR=new Map,wdb=new Map;
for(const w of holes.values()){const z=labelR(w);countsR.set(z,(countsR.get(z)??0)+1);wdb.set(code(w.q),w);}

const adj=[],index=new Map([[code(ref.q),0]]),queue=[ref];
for(let j=0;j<queue.length;j++){
 const w=queue[j],k=w.singles.join(",");let z=cachedG.get(k);
 if(!z){const u=G.find(t=>same(mul(mul(t,a),inv(t)),G[w.singles[0]])&&same(mul(mul(t,b),inv(t)),G[w.singles[1]]));z=G.map(g=>mul(mul(u,g),inv(u)));cachedG.set(k,z);}
 const f=z.map(g=>ids.get(key(mul(g,w.g)))).concat(z.map(g=>48+ids.get(key(mul(g,w.h)))));
 const N=[];for(const {w:q} of rholes){
  const c=code(q.q.map(i=>f[i]));if(!index.has(c)){index.set(c,queue.length);queue.push(wdb.get(c));}N.push(index.get(c));
 }
 adj.push(N);
}
if(adj.length!==432||adj.some((r,i)=>r.length!==147||new Set(r).size!==147||r.some(j=>!adj[j].includes(i))))throw Error("component");
return adj;

}
const adj=component();
{
const R=[-147,-21,-12,-6,-3,0,3,6,12,21,147].map(BigInt);
const act=(v,r)=>adj.map((L,i)=>L.reduce((s,j)=>s+v[j],-r*v[i]));
const root=adj.map((_,i)=>i===0?1n:0n);
let f=root;for(const r of R)f=act(f,r);if(f.some(Boolean))throw Error("annihilator");
const times=R.map(r=>{let p=root, d=1n;for(const s of R)if(r!==s){p=act(p,s);d*=r-s;}const a=432n*p[0];if(a%d)throw Error("trace");return Number(a/d);});
if(String(times)!=="1,11,20,60,28,192,28,60,20,11,1")throw Error("spectrum");
}
{

function nu(x,p){let k=0;while(x%p===0){x/=p;k++;}return k;}
const R=[-147,-21,-12,-6,-3,0,3,6,12,21,147], K=[1,11,20,60,28,192,28,60,20,11,1];
function tree(p){return R.reduce((s,r,i)=>r===147?s:s+K[i]*nu(147-r,p),-nu(432,p));}
function smith(p,e){
 const n=adj.length-1;let m=p**e,r=0;
 const A=adj.slice(0,n).map((v,i)=>{const a=new Int32Array(n);a[i]=147%m;for(const j of v)if(j<n)a[j]=m-1;return a;});
 function inverse(a,m){let b=m,x=1,y=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1)throw Error("inverse");return (x%m+m)%m;}
 const count=[];
 for(let e0=0;e0<e&&r<n;e0++){
  const init=r;
  for(let k=0;k<n;k++){
   let i=r;while(i<n&&A[i][k]%p===0)i++;
   if(i===n)continue;
   [A[i],A[r]]=[A[r],A[i]];
   const w=A[r],z=inverse(w[k],m);
   for(let j=0;j<n;j++)if(w[j])w[j]=(w[j]*z)%m;
   for(let t=r+1;t<n;t++){
    const v=A[t],z=v[k];if(z)for(let j=0;j<n;j++)if(w[j]){
     const u=v[j]-(z*w[j]%m);v[j]=u<0?u+m:u;
    }
   }
   r++;
  }
  count.push(r-init);m/=p;
  for(let i=r;i<n;i++)for(let j=0;j<n;j++){if(A[i][j]%p)throw Error("elimination");A[i][j]/=p;}
 }
 return [count,r];
}
const results=[];for(const [p,e] of [[2,12],[3,8],[5,5],[7,5],[17,3],[47,2],[53,2]]){
 const k=smith(p,e), val=tree(p), found=k[0].reduce((s,x,i)=>s+x*i,0);
 results.push([p,e,val,found,k]);if(val!==found||k[1]!==431)throw Error("valuation "+JSON.stringify(results));
}
if(JSON.stringify(results)!=="[[2,12,181,181,[[392,5,0,0,6,24,0,0,4],431]],[3,8,567,567,[[224,56,38,37,59,14,3],431]],[5,5,76,76,[[383,20,28],431]],[7,5,408,408,[[216,22,193],431]],[17,3,60,60,[[371,60],431]],[47,2,60,60,[[371,60],431]],[53,2,20,20,[[411,20],431]]]")throw Error("Smith table");console.log(results);
}
```
