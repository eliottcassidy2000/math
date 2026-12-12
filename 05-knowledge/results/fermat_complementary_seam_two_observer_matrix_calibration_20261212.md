# Two individually invisible marks decode a whole binary cross-cut

2026-12-12. This strengthens the [complementary parallel-seam norm](fermat_complementary_parallel_seam_artin_schreier_norm_20261212.md) in two directions: one fixed two-mark experiment decodes any split cross-cut, and a complete census extends four-port sufficiency to eight uncalibrated ports. The calibration is a different interface from [Hadamard's pendant tags](https://github.com/eliottcassidy2000/math/commit/feafee1e6dacb6f26dfa6f8e3973de76bc63b623): here a mark adds a vertex of the red interaction graph, and hence one port in its complementary physical encoding; it does not tap either endpoint factor directly.

## Two marks, with no signal from either alone

Let C,I be labeled disjoint sets. A binary C-by-I rectangle M gives the cross edges of the red graph, with C a clique and I independent. Add a port x adjacent to all of C and none of I, and a port y adjacent to x but no original port. The marks are fixed by the partition, independent of M.

For c in C and i in I, the red graph on {y,x,c,i} contains y–x and x–c, and its only remaining possible edge is c–i. Thus it is the induced path y–x–c–i exactly when M_ci=1. Its normalized complementary-seam coefficient is

    1 + z² + M_ci z⁴.

Reading those |C||I| marked cards recovers the entire rectangle in its specified row and column order. This quartet identity itself does not need the clique or independent prescriptions, since the card contains only one vertex of each bank. Their role is to guarantee invisibility and sharpness:

* Port y alone is isolated. Port x alone is invisible relative to adding an isolated port of the same size, on every induced subset, by [Cauchy's split attachment law](https://github.com/eliottcassidy2000/math/commit/c1ac2a5690e3f91ac3b44b3d15cb03d625612758). The extra adjacency is detectable only when both marks are present.
* Two are necessary if every observer is required to be uniform on each of the two banks. With no observer, or any one observer assigned one of the four uniform adjacency patterns, the all-zero and all-one rectangles yield cographs, so every seam coefficient agrees on the same labels. To see this, isolate/universal patterns preserve cographs. For adjacency exactly to C the result is a larger clique plus isolates when M=0 and the join of C with an independent bank when M=1. For adjacency exactly to I it is a star disjoint from C when M=0; when M=1 its complement is a star on C plus the observer, disjoint from an I-clique. Both rectangles are distinct whenever both banks are nonempty.

This is an exact binary rectangle decoder without a larger palette. It is not minimality for nonuniform observers, alternative measurement models, or unlabeled tournaments.

## Another symmetry of an unmarked split chart

The norm is unchanged under swapping the clique and stable roles while retaining the same M, on every labeled subset. Unlike the marked construction above this gives a second universal loss operation, not extra data.

For a=|C|, b=|I| and d=b−a set D(u)=det(uI_a+MMᵀ). The split characteristic calculation gives χ(t)=t^d(D+tD'); hence

    χ(t)χ(t+1)=u^d R(D),    R(D)=D²+DD'+u(D')²,    u=t²+t.

After swapping roles, D becomes u^dD by the rectangular determinant identity det(I+AB)=det(I+BA), and the new outer power is u^(-d). For every integer d in F₂(u), R(u^dD)=u^(2d) R(D): the two terms involving (d mod 2) u^(2d−1)D² cancel. Thus the characteristic product is unchanged, so the half-characteristic norm is unchanged as well, because graph size is fixed and squaring is injective. As ordinary global complementation both swaps the roles and flips every cross bit, the unmarked pencil is also unchanged by M↦J+M with the original roles fixed.

## Eight uncalibrated ports: even co-degrees suffice

For the induced-P4 hypergraph, form the symmetric co-degree matrix, counting on its diagonal how many hyperedges contain a port, and off diagonal how many contain the specified pair. Sort the entries of each row, then sort the collection of these rows. This intentionally forgets more than the full hypergraph.

Across **all 12,346 unlabeled binary graphs on eight vertices**, there are 2,711 such signatures. No signature contains two different full-port complementary seam reads. The same check holds on all smaller orders. Therefore the four-port data determines the entire pencil through **eight** ports, by restricting to any selected subset and extracting its signature. Using Cauchy's [primeval factorization](https://github.com/eliottcassidy2000/math/commit/c1ac2a5690e3f91ac3b44b3d15cb03d625612758), this extends to arbitrary total size whenever every induced-P4 component has at most eight vertices. No claim at order nine for a large connected piece.

The census is exact without a catalogue of labeled graphs: start at one vertex and append a vertex with each possible neighborhood to each representative of order n−1. Every order-n graph occurs by some deletion. For canonicalization, refine degree classes by the multiset of neighbor colors to stabilization, then minimize the adjacency mask over permutations within the canonically ordered color classes. An isomorphism respects every refinement; conversely identical final adjacency masks are a literal isomorphism. The code then discards graph adjacency after computing the co-degree signature and uses independent red and blue matching recurrences to compute the full norm.

The physical dictionary here still uses marked finite graphs and does not make an analytic absolute-shtuka identification.

## Replay

4,608 literal two-tag reads on every 3-by-3 cross-cut, 32,768 clique/stable swap checks, and 512 one-tag indistinguishability checks, in addition to the exact eight-vertex graph census.

```js

const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
const lists=Array.from({length:9},(_,n)=>{const es=[],ix=Array.from({length:n},()=>Array(n).fill(0));for(let j=1;j<n;j++)for(let i=0;i<j;i++){ix[i][j]=ix[j][i]=2**es.length;es.push([i,j]);}return {es,ix};});
const adj=(n,g)=>{const a=Array(n).fill(0);lists[n].es.forEach(([i,j],k)=>{if(g&(1<<k)){a[i]|=1<<j;a[j]|=1<<i;}});return a;};
function canon(n,g){
 const a=adj(n,g),ix=lists[n].ix;
 let col=a.map(pop);
 while(true){
  const k=Array.from({length:n},(_,i)=>[col[i],...col.filter((_,j)=>a[i]>>j&1).sort((x,y)=>x-y)].join(""));
  const types=[...new Set(k)].sort(),next=k.map(x=>types.indexOf(x));if(next.every((_,i)=>next.every((_,j)=>(next[i]===next[j])===(col[i]===col[j])))){col=next;break;}col=next;
 }
 const groups=Array.from({length:Math.max(...col)+1},()=>[]);col.forEach((x,i)=>groups[x].push(i));
 const want=groups.flatMap(G=>G.map(()=>G));const p=[];let best=2**lists[n].es.length;
 function dfs(k,mask,s){
  if(k===n){if(s<best)best=s;return;}
  for(const v of want[k])if(!(mask>>v&1)){
   let T=s;for(let j=0;j<k;j++)if(a[v]>>p[j]&1)T+=ix[k][j];
   if(T<best){p[k]=v;dfs(k+1,mask|(1<<v),T);}
  }
 }
 dfs(0,0,0);return best;
}
function canonP4(n,E,co){
 const d=co.map(row=>row.slice().sort((a,b)=>a-b).join(","));const keys=[...new Set(d)].sort(),gr=keys.map(k=>d.map((x,i)=>x===k?i:-1).filter(i=>i>=0)),want=gr.flatMap(G=>G.map(()=>G));
 let best=null;const p=[];
 function dfs(k,mask){
  if(k===n){
   const out=E.map(e=>e.reduce((t,x)=>t|(1<<p[x]),0)).sort((x,y)=>x-y).join(",");
   if(best===null||out<best)best=out;return;
  }
  for(const v of want[k])if(!(mask>>v&1)){p[v]=k;dfs(k+1,mask|(1<<v));}
 }dfs(0,0);return best;
}
function info(n,g){
 const a=adj(n,g),F=(1<<n)-1,X=[new Uint8Array(F+1),new Uint8Array(F+1)], E=[],co=Array.from({length:n},()=>Array(n).fill(0));
 for(let z=0;z<2;z++){
  const H=X[z];H[0]=1;
  for(let s=1;s<=F;s++){const x=s&-s,i=31-Math.clz32(x),r=s^x;let f=H[r];for(let m=r;m;m&=m-1){const y=m&-m,j=31-Math.clz32(y);if((a[i]>>j&1)!==z)f^=H[r^y]<<1;}H[s]=f;}
 }
 const mul=(a,b)=>{let z=0;for(;b;b>>=1,a<<=1)if(b&1)z^=a;return z;};
 for(let s=1;s<=F;s++)if(pop(s)===4&&(mul(X[0][s],X[1][s])&16)){
   const v=a.map((_,i)=>i).filter(i=>s>>i&1);E.push(v);for(const i of v)for(const j of v)co[i][j]++;
 }
 const inv=co.map(row=>row.slice().sort((a,b)=>a-b).join(",")).sort().join(";");
 return {g,E,co,inv,norm:mul(X[0][F],X[1][F])};
}
function search(max){
 let S=new Set([0]);
 for(let n=2;n<=max;n++){
  const T=new Set(),p=2**((n-1)*(n-2)/2);
  for(const g of S)for(let a=0;a<1<<(n-1);a++)T.add(canon(n,g+p*a));
  let collision=null,mixed=0,types=new Map();
  for(const g of T){const x=info(n,g);if(!types.has(x.inv))types.set(x.inv,[]);types.get(x.inv).push(x);}
  for(const grp of types.values())if(grp.some(x=>x.norm!==grp[0].norm)){
   mixed++;const top=new Map();for(const x of grp){const k=canonP4(n,x.E,x.co),v=top.get(k);if(v&&v.norm!==x.norm&&!collision)collision={x:x.g,y:v.g,norm:x.norm,other:v.norm,hypergraph:k};top.set(k,x);}
  }
  console.log({n,graphs:T.size,hypergraphFilter:types.size,mixed,collision});S=T;
 }
}
search(8);

const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;a<<=1;b>>=1;}return z;};
const bits=x=>x.toString(2).replace(/0/g,"").length;
const shift=h=>{let p=1,z=0;while(h){if(h&1)z^=p;h>>=1;p^=p<<1;}return z;};
const U=6,upow=k=>{let u=1;while(k--)u=mul(u,U);return u;};
const blank=n=>Array.from({length:n},()=>Array(n).fill(0));
const edge=(A,i,j)=>{A[i][j]=A[j][i]=1;};
function halves(A){
 const n=A.length,N=1<<n,M=new Uint8Array(N),H=new Uint8Array(N);M[0]=H[0]=1;
 for(let s=1;s<N;s++){const i=31-Math.clz32(s&-s),r=s^(1<<i);let z=M[r];
  for(let m=r;m;m&=m-1){const x=m&-m,j=31-Math.clz32(x);if(A[i][j])z^=M[r^x]<<1;}
  M[s]=z;let d=bits(s)>>1,to=0;for(let j=0;j<=d;j++)if(z>>j&1)to|=1<<(d-j);H[s]=to;
 }return H;
}
function norm(h){return mul(h,shift(h));}
function check(x,y,msg){if(x!==y)throw Error(msg+" "+x+" != "+y);}

let probes=0, swapChecks=0, oneTagChecks=0;
for(let mask=0;mask<512;mask++){
 const A=blank(8),S=blank(6),T=blank(6);
 for(let i=0;i<3;i++){
  edge(A,i,6);
  for(let j=i+1;j<3;j++){edge(A,i,j);edge(S,i,j);edge(T,i+3,j+3);}
  for(let j=0;j<3;j++)if(mask>>(3*i+j)&1){edge(A,i,j+3);edge(S,i,j+3);edge(T,i,j+3);}
 }
 edge(A,6,7);
 const B=A.map((r,i)=>r.map((v,j)=>i===j?0:v^1)),a=halves(A),b=halves(B);
 for(let i=0;i<3;i++)for(let j=0;j<3;j++){
  const s=(1<<i)|(1<<(j+3))|64|128;
  const p=mul(a[s],b[s]);check(p,(mask>>(3*i+j)&1)?21:20,"two-tag norm");probes++;
 }
 const v=halves(S),w=halves(T);
 for(let s=0;s<64;s++){
  check(norm(v[s]),norm(w[s]),"switch clique and independent roles");
  swapChecks++;
 }
}
for(let m=0;m<4;m++){
 const h=[0,1].map(bit=>{
  const A=blank(7);
  for(let i=0;i<3;i++){
   for(let j=i+1;j<3;j++)edge(A,i,j);
   for(let j=3;j<6;j++)if(bit)edge(A,i,j);
   if(m&1)edge(A,i,6);if(m&2)edge(A,i+3,6);
  }return halves(A);
 });
 for(let s=0;s<128;s++){check(norm(h[0][s]),norm(h[1][s]),"uniform one-tag blindness");oneTagChecks++;}
}
console.log({probes,swapChecks,oneTagChecks});

```
