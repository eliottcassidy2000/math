# Erdős #600: position-affine voltage covers escape the 81-point trap

**Proved, restricted cover family.** Every nontrivial connected triangle-preserving abelian cover of the 81-point affine-polar graph whose voltage is affine in its position admits at least \(N/9\) insertions at book cap two, with no deletions. When the linear part is bilinear in position and direction (including both the old directional and alternating-bilinear families, and their sums), the guarantee is \(N/3\). Here \(N\) is the order of the cover. This addresses the affine-position gap between the [directional construction](https://github.com/eliottcassidy2000/math/blob/4273ba3051a992592ad03cce4a877206c97d64a2/research/erdos600_affine_polar_abelian_voltage_cover_escape_20261212.md) and [pure alternating-bilinear gains](https://github.com/eliottcassidy2000/each-problem/blob/main/erdos-600/affine-polar-81-ternary-cover-test.md). It concerns the \(r=2\) insertion mechanism; it does not settle the [asymptotic threshold-gap problem](https://conjectures.io/problems/erdos600-erdos-600-parts-i).

## Model and a local moment witness

Let \(V=\mathbb F_3^4\), with \(Q(x)=x_1x_2+x_3^2+x_4^2\), polar form \(P(x,w)=Q(x+w)-Q(x)-Q(w)\), and \(D=\{u\ne0:Q(u)=0\}\). Old edges have displacement in \(D\); their unique triangle is the affine line in that direction. Let an abelian deck \(A\) have oriented voltage
\[
 f(x,u)=\ell_u(x)+c_u,\qquad (x,u)\in V\times D ,
\]
where \(\ell_u\) is a homomorphism in \(x\), and opposite directed edges have opposite voltages. The gain around the base triangle \(x,x+u,x+2u\) in direction \(u\) is \(3c_u\). Thus every \(c_u\), as well as every \(\ell_u(x)\), is killed by 3; connectivity makes the whole deck elementary abelian. Any nonzero scalar quotient to \(\mathbb F_3\) is connected as a quotient graph. It is enough to find a suitable packing there: a nonempty scalar return class of size at most two contains a nonempty full-deck class of size at most two.

Fix a nonsingular displacement \(w\). Each of the six two-step routes \(w=u+v\) with \(u,v\in D\) has a scalar return \(a_j(x)=f(x,u)+f(x+u,v)\). Reversing the summands partitions the routes into three pairs, and a reversed pair has the same *linear part* \(L_i=\ell_u+\ell_v\) in \(x\), although it can have a different constant. A pair \((x,x+w)\) is eligible if a positive return multiplicity is one or two. Otherwise the six values have multiplicities divisible by three (only 6 or 3+3), so
\[
 \sum_j a_j(x)=\sum_j a_j(x)^2=0 \quad\text{in }\mathbb F_3.
\]
If the two moment polynomials vanish identically, their leading terms give \(L_1+L_2+L_3=0\) and \(L_1^2+L_2^2+L_3^2=0\). In characteristic three these imply \((L_1-L_2)^2=0\), hence \(L_1=L_2=L_3\). Thus unequal pair slopes force a nonzero polynomial of degree at most two. It is nonzero on at least \(27\) of the \(81\) starts, by the degree-two finite-grid zero bound; all those starts are eligible.

Opposite directions have \(\ell_{-u}=-\ell_u\). The three-way slope-equality system for all \(w\) has rank six on the ten unoriented directions, as in the directional analysis and replayed below. Its kernel is precisely the four-dimensional space of linear directional functions, since such functions are in the kernel. Applying it to each coordinate of \(\ell\) shows that either some \(w\) has unequal pair slopes, giving at least 27 eligible starts, or \(\ell_u(x)=B(x,u)\) for a bilinear \(B\).

## The bilinear branch includes mixed, not just pure, voltages

Split \(B=S+K\) into symmetric and alternating parts. Subtract the gauge potential difference of \(S(x,x)/2\). The new gains are \(K(x,u)+c'_u\) with \(c'\) odd in \(u\). Subtract a linear potential to set \(c'\) to zero on four independent marked directions. The normalized scalar data now have six free alternating and six free directional entries. Routes to \(x+w\) have return
\[
 K(x,w)+c'_u+c'_v+K(u,v).
\]
Hence multiplicities depend on \(w\) only, not \(x\). The first-moment condition at all \(w\) gives a rank-four linear test on the normalized six directional entries: it is just the sum of the three directional pair returns (the two alternating signs cancel). Thus only nine directional words need to be checked against the \(3^6=729\) alternating words. The replay enumerates the resulting 6,561 exact cases. Only \((0,0)\) has no eligible displacement; every other case in that enumeration has at least 20. The zero pair is gauge-trivial and cannot give a connected nonzero \(\mathbb F_3\) quotient. Words failing the first-moment filter already have an eligible displacement by that filter. Thus some displacement has all 81 starts eligible, for every nontrivial bilinear scalar quotient, including mixed gains.

## A single polar layer prevents double charge

The new packing uses **one** nonsingular \(w\), not many displacements. Restrict the eligible starts to a single level of \(P(x,w)\). An eligible pair is then \((x,x+w)\), and we insert one full deck matching between these two fibers at a return with one or two old witnesses.

Any two pairs in the same level have distinct base endpoints: \(P(w,w)=2Q(w)\ne0\) prevents an endpoint exchange. For starts \(x,y\) in that level, put \(z=y-x\). Among the two pairs' endpoints, same-role adjacencies require \(Q(z)=0\), and opposite-role adjacencies require \(Q(z\pm w)=0\). Since \(P(z,w)=0\) and \(Q(w)\ne0\), these two adjacency types cannot coexist. To charge the same old edge twice, each of its endpoints would have to be joined to the other endpoint of the opposite inserted pair. In particular an old adjacency would have to survive flipping one endpoint's role, impossible here. Unlike an independent-set packing, this argument **allows** old edges between the chosen endpoints. The replay also checks every same-layer pair of pairs.

New edges are a matching, so a new triangle cannot use two of them. Each new edge has one or two pages and each old edge receives at most one additional page. For at least 27 eligible starts some level has at least 9, giving \(9|A|=N/9\) insertions. In the bilinear case one level has all 27 of its starts eligible, giving \(27|A|=N/3\). For that fixed displacement this is the maximum possible number of disjoint base pairs, because the lines parallel to \(w\) have three points each.

## What remains

Without position-affineness, the vanishing first and second moments still hold for any scalar ternary cover without eligible chords. But the swapped routes need not have the same highest-order coefficient in a position chart, and the above finite step does not classify arbitrary covers. Even eliminating all such local traps would still need a structural reduction from general extremal graphs to these covers.

## Exact replay

The finite part checks the slope and first-moment ranks, the mixed bilinear cases surviving the necessary first-moment test, and all 180 geometric level packings.

```js
const mod=x=>(x%3+3)%3, ids=Array.from({length:81},(_,i)=>i);
const V=ids.map(i=>Array.from({length:4},(_,j)=>Math.floor(i/3**j)%3));
const code=v=>v.reduce((s,x,i)=>s+mod(x)*3**i,0), nz=i=>code(V[i].map(x=>-x));
const sub=(i,j)=>code(V[i].map((a,k)=>a-V[j][k]));
const Q=([a,b,c,d])=>mod(a*b+c*c+d*d), D=ids.filter(i=>i&&Q(V[i])===0), nzD=D.slice().sort((a,b)=>a-b).filter(i=>i<nz(i));
const idx=new Map(nzD.flatMap((a,i)=>[[a,[i,1]],[nz(a),[i,-1]]]));
const P=[],pairs=[],first=[],coef=[];
for(const w of ids.filter(i=>Q(V[i])!==0)){
 const dec=D.map(u=>[u,sub(w,u)]).filter(([,v])=>idx.has(v));
 if(dec.length!==6)throw Error("six");
 const tr=([u,v])=>{const c=Array(10).fill(0);for(const a of [u,v]){const [i,s]=idx.get(a);c[i]+=s;}return c;};
 const lattice=dec.filter(([u,v])=>u<v).map(tr);pairs.push(lattice);
 first.push(lattice[0].map((z,i)=>z+lattice[1][i]+lattice[2][i]));
 coef.push(dec.map(([u,v])=>{let c=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)c.push(mod(V[u][i]*V[v][j]-V[u][j]*V[v][i]));return [tr([u,v]),c];}));
}
function rank(A,k){const Z=A.map(r=>r.map(mod));let p=0;for(let j=0;j<k;j++){let s=p;while(s<Z.length&&!Z[s][j])s++;if(s===Z.length)continue;
 [Z[p],Z[s]]=[Z[s],Z[p]];const z=Z[p][j];Z[p]=Z[p].map(y=>mod(y*z));for(let i=p+1;i<Z.length;i++){const f=Z[i][j];Z[i]=Z[i].map((y,h)=>mod(y-f*Z[p][h]));}p++;}return p;}
const diff=pairs.flatMap(L=>L.slice(1).map(row=>row.map((x,i)=>x-L[0][i])));
const zero=[0,1,2,4],var6=[3,5,6,7,8,9], words=Array.from({length:729},(_,k)=>Array.from({length:6},(_,i)=>Math.floor(k/3**i)%3));
const proj=first.map(x=>var6.map(i=>x[i]));
const candidates=words.filter(u=>proj.every(v=>mod(v.reduce((s,c,i)=>s+c*u[i],0))===0));
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
const rows=coef.map(L=>L.map(([c,a])=>[var6.map(i=>c[i]),a]));
let bad=0, best=100,hist={};
for(const a of candidates)for(const b of words){
 let good=0;
 for(const L of rows){const z=[0,0,0];for(const [v,c] of L)z[mod(dot(v,a)+dot(c,b))]++;
  good+=z.some(k=>k===1||k===2);
 }
 if(!good)bad++;else best=Math.min(best,good);hist[good]=(hist[good]??0)+1;
}
print({rankDiff:rank(diff,10),rankFirst:rank(first,10),frame:rank(zero.map(i=>V[nzD[i]]),4),candidates:candidates.length,bad,best,hist});
// Independent check of the charge-separation construction, at the base level.
for(const w of ids.filter(i=>Q(V[i])!==0)){
 const bw=x=>{const z=V[x],v=V[w];return mod(z[0]*v[1]+z[1]*v[0]+2*z[2]*v[2]+2*z[3]*v[3]);};
 for(let a=0;a<3;a++){
   const starts=ids.filter(x=>bw(x)===a), E=starts.map(x=>[x,sub(x,nz(w))]);
   if(E.length!==27||new Set(E.flat()).size!==54)throw Error("matching");
   for(let i=0;i<E.length;i++)for(let j=0;j<i;j++)for(let p=0;p<2;p++)for(let q=0;q<2;q++){
     const u=E[i],v=E[j];const adj=(a,b)=>a!==b&&Q(V[sub(a,b)])===0;
     if(adj(u[p],v[q])&&adj(u[1-p],v[q])&&adj(u[p],v[1-q]))throw Error("double charge");
   }
 }
}

```

## Lift controls

On the full three-sheet lift, the following two independent examples each select 27 base edge pairs from one polar level and insert 81 new edges. Both have 2,349 one-page edges and 162 two-page edges after insertion. The nonlinear example is only a control for the uniform \(N/9\) guarantee, not proof that \(N/3\) holds throughout the nonlinear branch.

```js

const P=(x,w)=>mod(V[x][0]*V[w][1]+V[x][1]*V[w][0]+2*V[x][2]*V[w][2]+2*V[x][3]*V[w][3]);
const add=(x,y)=>sub(x,nz(y));
function check(label,f){
 const H=Array.from({length:243},()=>new Set);
 function link(i,j){H[i].add(j);H[j].add(i);}
 for(const x of ids)for(const u of D)for(let g=0;g<3;g++)link(3*x+g,3*add(x,u)+mod(g+f(x,u)));
 const on=new Set([0]);let todo=[0];for(let i=0;i<todo.length;i++)for(const v of H[todo[i]])if(!on.has(v)){on.add(v);todo.push(v);}
 if(on.size!==243)throw Error("sample disconnected");
 function pages(x,y){let r=0;for(const z of H[x])if(H[y].has(z))r++;return r;}
 for(let i=0;i<243;i++)for(const j of H[i])if(i<j&&pages(i,j)!==1)throw Error("old");
 let best=[];
 for(const w of ids.filter(i=>Q(V[i])!==0)){
  const L=[[],[],[]];
  for(const x of ids){const y=add(x,w);for(let g=0;g<3;g++){const p=pages(3*x,3*y+g);if(p===1||p===2){L[P(x,w)].push([x,y,g]);break;}}}
  for(const b of L)if(b.length>best.length)best=b;
 }
 let N=0;for(const [x,y,t] of best)for(let g=0;g<3;g++){link(3*x+g,3*y+mod(g+t));N++;}
 const hist={};for(let i=0;i<243;i++)for(const j of H[i])if(i<j){const p=pages(i,j);if(p<1||p>2)throw Error("cap");hist[p]=(hist[p]??0)+1;}
 print({label,added:N,hist});
}
const v=nzD[0],ln=x=>V[x][0];
check("nonlinear directional slope",(x,u)=>u===v?ln(x):u===nz(v)?-ln(x)+ln(v):0);
check("mixed alternating plus directional",(x,u)=>mod(V[x][0]*V[u][1]-V[x][1]*V[u][0]+(u===v?1:u===nz(v)?-1:0)));

```
