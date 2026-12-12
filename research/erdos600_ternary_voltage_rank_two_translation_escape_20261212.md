# Erdős #600: no ternary trap with two independent translation symmetries

**Proved by finite exact exhaustion.** Let the base be the 81-point affine-polar graph on \(\mathbb F_3^4\). A connected triangle-preserving ternary cover whose voltage class is fixed by a two-dimensional group of base translations always has an insertable chord at book cap two. In fact it admits at least \(N/27\) simultaneous insertions using one displacement and a polar level. The voltage can have arbitrary position dependence. This narrows the outstanding [73-parameter scalar problem](https://github.com/eliottcassidy2000/each-problem/blob/dc135ece7427e0d1cde171665b0ea7a7e39b99e4/erdos-600/arbitrary-ternary-voltage-moment-filtration.md); it does not solve all covers or [Erdős #600](https://conjectures.io/problems/erdos600-erdos-600-parts-i?mode=counterexample).

## 1. The symmetry is on voltage classes, not on a chosen chart

Let \(Q(x)=x_1x_2+x_3^2+x_4^2\). Adjacent sites differ by a nonzero singular vector. A voltage is an antisymmetric function on edges with sum zero around every base triangle. Two voltage charts are equivalent when their difference is a vertex coboundary; equivalence relabels the three deck copies at each vertex. Normalize to zero on a fixed spanning tree, uniquely after setting the potential at its root to zero.

For a subgroup \(H\le V\), say the class is fixed by \(H\) if pullback by every translation \(x\mapsto x+h\) preserves its class. This is weaker than requiring the normalized chart to be pointwise invariant. For a ternary regular cover it also follows whenever the translations in \(H\) lift to automorphisms of the cover: a lift acts on its cyclic deck by either identity or inversion. Its cube covers the identity and hence is a deck transformation, so its induced action has cube one. Inversion is excluded. The compatible lift therefore acts by an additive potential on the voltage. No splitting of the lifts into a commuting group is assumed.

Under absence of an eligible chord, for each nonedge the six returns have multiplicities divisible by three. Equivalently their first and second moments in \(\mathbb F_3\) vanish. The [prior exact filtration](https://github.com/eliottcassidy2000/each-problem/blob/dc135ece7427e0d1cde171665b0ea7a7e39b99e4/erdos-600/arbitrary-ternary-voltage-moment-filtration.md) gives dimension 73 after triangle, first-moment, and gauge constraints. The replay below independently recovers those ranks before using any symmetry.

## 2. Restrict the remaining finite search to four orbits

Write the 73 free tree-normalized coordinates as a vector \(z\). For every translation \(h\), construct its action by translating edge linear forms, subtracting their new spanning-tree potential, and evaluating the result at the 73 free edges. Fixed classes satisfy ordinary linear equations in \(z\).

Enumerate all 130 two-dimensional subspaces of the four-dimensional coordinate space (as intersections of two hyperplanes). Polar reflections in nonsingular vectors preserve the base graph and conjugate translations. They group the 130 planes into four orbits. The spectrum of the number of nonzero singular vectors in a plane distinguishes the three large types, but the two orbits with two singular vectors must be kept separate. Here points are numbered by their four base-three digits, with \(x_1\) the least significant digit. The table summarizes the exact checks:

| Orbit size | Representative plane (point IDs) | Fixed linear dimension | Candidates passing first two tested gaps, excluding zero | Nonzero survivors |
|---:|---|---:|---:|---:|
| 45 | 0,9,18,27,36,45,54,63,72 | 14 | 321488 | 0 |
| 20 | 0,3,6,27,30,33,54,57,60 | 17 | 8680202 | 0 |
| 45 | 0,5,7,27,32,34,54,59,61 | 18 | 26040608 | 0 |
| 20 | 0,5,7,38,40,42,73,75,80 | 17 | 8680202 | 0 |

The orbit calculation uses only the explicit reflections \(x\mapsto x-P(x,w)w/Q(w)\), so it does not depend on a classification theorem about subspaces. Test a representative of each orbit. For an \(H\)-fixed class the unordered nonedges need only be tested once per \(H\)-orbit: shifting by a translation in \(H\) changes all six returns for a given pair by one common voltage offset. Each orbit has size nine. Thus there are 270 remaining gap tests.

**Exact exhaustive filter.** For a gap subtract its first route from all six routes. The remaining five differences must be either all zero or have exactly three equal nonzero entries, because the omitted route has difference zero and the only other size pattern allowed is \(3+3\). This gives exactly 21 allowed five-trit vectors. Each gap's five-trit vector is a linear function of the fixed coordinates. Split those coordinates in two halves and tabulate the two lists of five-trit contributions. For the first two gaps, index the second list by its pair of contributions. For each first-half vector, each of the \(21^2\) allowed pairs determines exactly one lookup key. This enumerates every full assignment satisfying the two gaps, without scanning or rejecting any other assignment implicitly. Test the remaining gaps on every retrieved nonzero assignment. The last column of the table certifies that none survives. The two-gap order is chosen just by linear rank to make the finite check faster.

## 3. From one chord to a simultaneous gain

The surviving first-moment nullspace contains only the trivial class after imposing all second-moment tests in the four fixed strata. Thus a connected ternary cover in this symmetry class has an eligible pair \(x,x+w\). Every translate of this pair by \(H\) is eligible. These are nine distinct starts with the same nonsingular displacement. At least three lie on one of the three levels of the polar coordinate \(P(x,w)\).

Use the [one-level packing](https://github.com/eliottcassidy2000/math/blob/2201da49fb7fc784f9255675c6afc24f9aa4813a/research/erdos600_affine_position_voltage_moment_escape_20261212.md): their pairs have disjoint endpoints, and no old edge can receive two charges. Insert the entire deck matching for one eligible return class at each pair. This gives at least \(3|A|=N/27\) insertions, retaining cap two and the old triangles. The same follows for a nontrivial regular abelian cover with such a connected ternary quotient, since a full return class within an eligible scalar class has size at most two. If the polar coordinate is constant on the chosen \(H\)-coset, all nine starts may be used.

The remaining possibility for a scalar no-chord cover has translation stabilizer of dimension at most one. The same linear replay gives dimensions 37 and 28 for the fixed first-moment spaces of a single singular and nonsingular translation direction, respectively; those are not excluded here. This symmetry bound is independent of the concurrent [quartic leading-layer reduction](https://github.com/eliottcassidy2000/math/commit/e341142345c693761a57b4d350cccf8ef8844938).

## Exact replay

All arithmetic is in \(\mathbb F_3\), with bitsets used only for elimination. The replay includes the 73-dimensional linear reduction and all four searches.

```js
const print=console.log, text=print;

const id=Array.from({length:81},(_,i)=>i), mod=x=>(x%3+3)%3,V=id.map(i=>[0,1,2,3].map(j=>Math.floor(i/3**j)%3)), idx=x=>x.reduce((s,y,j)=>s+mod(y)*3**j,0),sub=(i,j)=>idx(V[i].map((v,k)=>v-V[j][k])),add=(i,j)=>idx(V[i].map((v,k)=>v+V[j][k])),Q=([a,b,c,d])=>mod(a*b+c*c+d*d);
const adj=(i,j)=>i!==j&&Q(V[sub(i,j)])===0;
let n=0, edge=id.map(()=>[]), E=[];for(let x of id)for(let y of id)if(x<y&&adj(x,y)){const p=1n<<BigInt(n++);edge[x][y]=[p,0n];edge[y][x]=[0n,p];E.push([x,y]);}
const plus=([a,b],[c,d])=>[((~(a|b))&c)|(a&(~(c|d)))|(b&d),((~(a|b))&d)|(b&(~(c|d)))|(a&c)];
const neg=([a,b])=>[b,a]; const zero=[0n,0n]; const piv=new Map, R=[];
function push(row){let z=row;while(z[0]||z[1]){let u=z[0]|z[1], p=u&(-u),w=piv.get(p);if(z[1]&p)z=neg(z);if(w) z=plus(z,neg(w));else {piv.set(p,z);R.push(z);return true;}}return false;}
const tri=[];for(let x of id)for(let y of id)if(x<y&&adj(x,y))for(let z of id)if(y<z&&adj(y,z)&&adj(z,x))tri.push(plus(plus(edge[x][y],edge[y][z]),edge[z][x]));
tri.forEach(push); const tr=piv.size;
const moments=[];for(let x of id)for(let y of id)if(x<y&&!adj(x,y)){let row=zero;for(let z of id)if(adj(x,z)&&adj(z,y))row=plus(row,plus(edge[x][z],edge[z][y]));moments.push(row);}
moments.forEach(push);text({edges:n,triangles:tri.length,tr,moments:moments.length,totalRank:piv.size,dim:n-piv.size,dimAfterGauge:n-piv.size-80});

const queue=[0], seen=new Set([0]), parent=Array(81).fill(-1);for(let i=0;i<queue.length;i++)for(const y of id)if(!seen.has(y)&&adj(queue[i],y)){parent[y]=queue[i];push(edge[queue[i]][y]);seen.add(y);queue.push(y);}
const basisEdge=E.map((_,i)=>piv.get(1n<<BigInt(i))),free=E.map((_,i)=>i).filter(i=>!basisEdge[i]),K=free.length;
const toF=new Map(free.map((i,j)=>[i,j])),fb=free.map((_,i)=>1n<<BigInt(i)),eb=E.map((_,i)=>1n<<BigInt(i)), B=E.map(()=>zero), L=id.map(()=>[]);
for(let i=n-1;i>=0;i--)if(toF.has(i))B[i]=[fb[toF.get(i)],0n];else{
 const [p,m]=basisEdge[i];for(let j=i+1;j<n;j++)if(p&eb[j])B[i]=plus(B[i],neg(B[j]));else if(m&eb[j])B[i]=plus(B[i],B[j]);
}
E.forEach(([x,y],i)=>{L[x][y]=B[i];L[y][x]=neg(B[i]);});
const X=id.map(t=>{
 const pot=id.map(()=>zero);
 queue.slice(1).forEach(v=>{const u=parent[v];pot[v]=plus(pot[u],L[add(u,t)][add(v,t)]);});
 return free.map((e,j)=>{const [x,y]=E[e];return plus(plus(L[add(x,t)][add(y,t)],plus(pot[x],neg(pot[y]))),[0n,fb[j]]);});
});

const U=id.filter(j=>j&&j<sub(0,j)), dot=(x,a)=>mod(V[x].reduce((s,c,j)=>s+c*V[a][j],0));
function nullBasis(k,bb){
 const base=bb.map(b=>piv.get(b)), loc=base.map((x,i)=>x?-1:i).filter(x=>x>=0);
 const C=bb.map(()=>new Uint8Array(loc.length));loc.forEach((a,j)=>C[a][j]=1);
 for(let i=k-1;i>=0;i--)if(base[i]){const [p,m]=base[i];
  for(let j=i+1;j<k;j++)if((p|m)&bb[j])for(let t=0;t<loc.length;t++)C[i][t]=(C[i][t]+((p&bb[j])?2:1)*C[j][t])%3;
 }
 return C;
}
function coords([p,m],C){
 const l=new Uint8Array(C[0].length);
 for(let j=0;j<K;j++)if((p|m)&fb[j])for(let t=0;t<l.length;t++)l[t]=(l[t]+((p&fb[j])?1:2)*C[j][t])%3;
 return l;
}
function repPairs(H){
 const out=[];
 for(let x=0;x<81;x++)for(let y=x+1;y<81;y++)if(!adj(x,y)){
  const old=81*x+y;let min=true;for(const t of H){const s=add(x,t),v=add(y,t);if(81*Math.min(s,v)+Math.max(s,v)<old){min=false;break;}}
  if(min)out.push([x,y]);
 }
 return out;
}
function tests(H,C){
 return repPairs(H).map(([x,y])=>{const Ls=id.filter(z=>adj(x,z)&&adj(z,y)).map(z=>plus(L[x][z],L[z][y]));
  if(Ls.length!==6)throw Error("wedge");
  return Ls.slice(1).map(z=>coords(plus(z,neg(Ls[0])),C));
 }).filter(L=>L.some(l=>l.some(x=>x)));
}
function census(C,T){
 let survivors=0;const k=C[0].length, m=3**k,v=new Uint8Array(k);
 for(let s=1;s<m;s++){
  for(let i=0;i<k;i++){if(++v[i]<3)break;v[i]=0;}
  let ok=true;
  for(const L of T){
   let ct=0,mark=0;
   for(const l of L){let z=0;for(let j=0;j<k;j++)z+=l[j]*v[j];z%=3;
    if(z){if(!mark||z===mark){mark=z;ct++;}else {ok=false;break;}}
   }
   if(!ok|| (ct!==0&&ct!==3)){ok=false;break;}
  }
  if(ok)survivors++;
 }
 return survivors;
}

const groups=new Map; for(let i=0;i<U.length;i++)for(let j=0;j<i;j++){
 const H=id.filter(x=>dot(x,U[i])===0&&dot(x,U[j])===0);groups.set(H.join(),H);
}

// Translation planes grouped by finite polar reflections, no classification theorem needed.
const P=(x,w)=>mod(Q(V[add(x,w)])-Q(V[x])-Q(V[w]));
const refl=U.filter(w=>Q(V[w])!==0).map(w=>id.map(x=>idx(V[x].map((a,j)=>a-P(x,w)*Q(V[w])*V[w][j]))));
const unseen=new Set(groups.keys()),orbits=[];
while(unseen.size){
 const key=unseen.values().next().value;unseen.delete(key);
 const todo=[groups.get(key)];for(let i=0;i<todo.length;i++)for(const r of refl){
  const H=todo[i].map(x=>r[x]).sort((a,b)=>a-b),ky=H.join();if(unseen.delete(ky))todo.push(H);
 }
 orbits.push(todo);
}

const Z=243,Bits=Array.from({length:Z},(_,i)=>Array.from({length:5},(_,j)=>Math.floor(i/3**j)%3));
const packed=(a)=>a.reduce((s,x,i)=>s+x*3**i,0);
const ADD=Uint8Array.from({length:Z*Z},(_,i)=>packed(Bits[Math.floor(i/Z)].map((v,j)=>(v+Bits[i%Z][j])%3)));
const good=Bits.map((x,i)=>[x,i]).filter(([x,i])=>{const p=x.filter(v=>v>0);return i===0||p.length===3&&p.every(v=>v===p[0]);}).map(([,i])=>i);
const yes=Uint8Array.from({length:Z*Z},(_,i)=>+good.includes(ADD[i]));
const valid=Array.from({length:Z},(_,i)=>Uint8Array.from(Bits.map((_,j)=>j).filter(j=>yes[i*Z+j])));
function sortTests(G,k){
 const rest=G.slice(),out=[], tmp=Array.from({length:k},(_,i)=>1n<<BigInt(i));piv.clear();
 const R=rest.map(g=>g.map(r=>{let a=0n,b=0n;for(let i=0;i<k;i++){if(r[i]===1)a|=tmp[i];if(r[i]===2)b|=tmp[i];}return [a,b];}));
 while(rest.length){
  const p=new Map(piv); let best=0,num=-1;
  for(let i=0;i<rest.length;i++){
   piv.clear();for(const [k,v] of p)piv.set(k,v);
   R[i].forEach(push);if(piv.size>num){best=i;num=piv.size;}
  }
  piv.clear();for(const [k,v] of p)piv.set(k,v);
  if(num===p.size){out.push(...rest);break;}
  R[best].forEach(push);R.splice(best,1);out.push(rest.splice(best,1)[0]);
 }
 return out;
}
function table(G,k,first){
 const n=3**k,T=G.length,C=Array.from({length:k},(_,j)=>G.map(L=>packed(L.map(l=>l[first+j]))));
 const a=new Uint8Array(n*T);
 for(let i=1;i<n;i++){
  let s=0,z=i,f=1;while(z%3===0){z/=3;s++;f*=3;}
  const prev=(i-f)*T,cur=i*T,row=C[s];
  for(let t=0;t<T;t++)a[cur+t]=ADD[a[prev+t]*Z+row[t]];
 }
 return a;
}
function scan(C,G){
 const k=C[0].length,T=G.length,b=Math.floor(k/2),na=3**b,nb=3**(k-b);
 const A=table(G,b,0),B=table(G,k-b,b),head=new Int32Array(Z*Z).fill(-1),next=new Int32Array(nb);
 for(let j=0;j<nb;j++){const x=j*T,s=B[x]*Z+B[x+1];next[j]=head[s];head[s]=j;}
 let checked=0,found=[];
 for(let i=0;i<na;i++){
  const l=i*T,s0=valid[A[l]],s1=valid[A[l+1]];
  for(const x of s0)for(const y of s1)for(let j=head[x*Z+y];j>=0;j=next[j]){
   if(i===0&&j===0)continue;checked++;const r=j*T;
   let p=2;for(;p<T;p++)if(!yes[A[l+p]*Z+B[r+p]])break;
   if(p===T)found.push([i,j]);
  }
 }
 return {k,T,total:3**k-1,checked,found};
}
for(const O of orbits){const H=O[0];piv.clear();for(const t of H)X[t].forEach(push);
 const C=nullBasis(K,fb), G=sortTests(tests(H,C),C[0].length);
 const result=scan(C,G);if(result.found.length)throw Error('nonzero survivor');print({orbit:O.length,H,...result});
}

```
