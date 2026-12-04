# Where the 120-state packet sits inside Mathieu symmetry, and where a golden fold stops

Follow-up to the [marked Petersen/quintic torsors and projective tower](../120_marked_torsors_golden_tower_20261204/README.md). This note supplies two further exact structures, not a proof of a path-count conjecture.

## 1. The golden packet as a fiber of 40,320 Paley boards

Let \(A\) be the Paley tournament on \(\mathbb F_{23}\), using nonsquares as the winning differences, and \(\mathcal G\) the span of its binary rows. This is the punctured Golay code of dimension 12. Its even subcode \(V=\mathcal G^\perp\) has dimension 11. The full automorphism group of the code is \(M_{23}\); the stabilizer of this Paley orientation is \(K=23{:}11\). Indeed a transitive tournament on a prime number of vertices falls in the affine prime-degree case and the square multipliers fix this orientation. Its labeled copies with this same row span form \(M_{23}/K\), a set of 40,320 elements. The [ATLAS coset action](https://brauer.maths.qmul.ac.uk/Atlas/v3/permrep/M23G1-p40320B0) has this stabilizer. The 253 minimum-weight heptads carry the [ATLAS heptad action](https://brauer.maths.qmul.ac.uk/Atlas/v3/permrep/M23G1-p253bB0); a heptad has stabilizer \(H=2^4:A_7\), with kernel of order 16 on its seven sites.

The orders of \(H\) and \(K\) are coprime and multiply to \(|M_{23}|\). Thus \(H\) acts regularly on the 40,320 boards. On the heptad, choose an unordered pair. Its stabilizer in \(A_7\) acts on the complementary five sites as the full \(S_5\): an odd permutation there swaps the chosen pair as well. This gives the actual tower
\[
 40,320=\underbrace{21}_{\text{pair images}}\,
         \underbrace{120}_{\text{five-site markings}}\,
         \underbrace{16}_{\text{kernel choices}}.
\]
The S5 packet here is the same five-label marking space as the transitive orders, rooted cyclic tournaments, and oriented rooted Petersen pentagons. The pair image and marking choices require a reference pair and a choice of representative, not an isometry of arc edits.

## 2. Which Golay deformations really preserve the Paley orbit?

The replay enumerates the orbit using the permutations \(x\mapsto x+1,\ x\mapsto2x\), and the permutation \(x\mapsto x^3/9\) on squares or \(9x^3\) on nonsquares, fixing zero. It checks that all three preserve the code and that the resulting 40,320-board orbit has the required size. The distance counts from the base board are:

| Arc reversals | Boards |
|---:|---:|
| 0 | 1 |
| 100 | 506 |
| 104 | 506 |
| 108 | 1,012 |
| 112 | 1,518 |
| 116 | 1,518 |
| 120 | 4,807 |
| 124 | 8,096 |
| 128 | 6,072 |
| 132 | 9,200 |
| 136 | 5,819 |
| 140 | 1,012 |
| 144 | 253 |

The 506 closest boards form two \(K\)-orbits. Each difference graph has 19 sites of degree eight and four of degree twelve; the latter four induce a matching. Assign it the unique heptad containing those four sites. On each orbit this map is a bijection onto the 253 heptads. The two marked four-sets at each heptad meet in one site. This is an actual coordinate law for nearest deformations. Since these are relabelings, all keep the same Hamiltonian count.

**The linear space and its limits.** Every symmetric binary arc difference has rows in \(V\), so it lies in \(\wedge^2 V\), identifying \(u\wedge v\) with \(uv^{\mathsf T}+vu^{\mathsf T}\). One can recover its exterior coefficients by reading rows and columns at pivot coordinates of \(V\). The equivariant map
\[
 \kappa:\wedge^2 V\to V^*,\qquad
 \kappa(u\wedge v)(w)=\sum_i u_i v_i w_i
\]
is well-defined because \(V\) is self-orthogonal. Exact rank is 11. The three generator differences lie in its kernel, so by equivariance and telescoping all orbit differences do. The differences of the closest boards span a 44-dimensional space, hence already span the full kernel.

In fact all edge words in \(\wedge^2 V\) have weight divisible by four, not just the sampled orbit. Their edge-coordinate dot product is zero because the inner product of two elementary wedges is the determinant of the matrix of the four original dot products, and \(V\) is self-orthogonal. For an elementary wedge, partition coordinates by the three nonzero types \((1,0),(0,1),(1,1)\) of \((u_i,v_i)\). Their populations \(a,b,c\) are even, since \(u,v\) and their overlap have the corresponding even counts. The support is the cross-types, of size \(ab+ac+bc\), divisible by four. Self-orthogonality makes divisibility by four survive addition. This supplies a conceptual explanation of the distance step size independently of the orbit census.

The kernel is **not** a sufficient nonlinear test. Disjoint octads \(u,v\in V\) yield a \(K_{8,8}\) reversal of weight 64 in \(\ker\kappa\). For example the two bitmasks \(4196943,3375280\) give a valid tournament with exactly the original row code (its row rank is still 12), but not a Paley board. More strongly, take two such cuts, with disjoint masks within each cut, \((3410225,4441280)\) and \((1312345,6979970)\). Their symmetric difference reverses **88** arcs, still gives the same Golay row code, and keeps every outdegree equal to 11. It is not isomorphic to Paley, by the distance-100 census. This separates the same code, the same score sequence, and the same isomorphism class. The checker verifies 759 pairs of elementary cuts give a regular orientation below distance 100, with minimum 88 in that grammar. The 759 count is of cut pairs, not a count of distinct resulting boards; no global minimum for all code-preserving regular tournaments is claimed.

There is another exact 120 on the parity side: pin a coordinate \(i\) to zero in \(V\), giving a 10-dimensional subspace \(V_i\). Then \(\wedge^3 V_i\) has dimension \(\binom{10}{3}=120\). Pinning \(k\le6\) positions gives intersection dimension \(\binom{11-k}{3}\), as no dual code relation is supported there. Seven ordinarily have rank seven, giving dimension four, but a heptad has exactly one relation and gives dimension ten. This statement uses the pinned sectors and is not an identification with the independently catalogued irreducible 120-dimensional module.

## 3. The Fibonacci edge gives a last finite shell

[Dechant, Bœhm and Twarock](https://arxiv.org/abs/1110.5228) give the known folds \(A_4\to H_2,\ D_6\to H_3,\ E_8\to H_4\). One precise continuation puts two layers over every site of the rank-\(n\) path. Link two neighboring fibers by \(I_2\) except for the first edge, which uses \(F=\left(\begin{smallmatrix}0&1\\1&1\end{smallmatrix}\right)\). Use 2 on the Cartan diagonal and minus these link matrices. The doubled diagrams at ranks \(2,3,4\) are \(A_4,D_6,E_8\) (for \(n\ge3\) the doubled star has arm lengths \(1,n-2,n\)). The fiber eigenvectors \((1,\varphi)\) and \((\varphi,-1)\) split the quadratic form, since \(F\) has eigenvalues \(\varphi,-1/\varphi\).

Within a fiber the two simple reflections commute; their product restricts to a reflection in each summand. Projecting the simple roots onto the positive-golden summand gives two proportional copies of the folded simple system, with scale ratio \(\varphi\). The orbit images give two complete root shells, of sizes \(10+10,30+30,120+120\). This uses the known finite root-system sizes and the odd edge labels, which put all simple roots in one orbit under the folded reflections. The independent replay generates all 20, 60, 240 doubled roots, projects them with exact coefficients in \(\mathbb Z[\varphi]\), and verifies both energies and their populations.

The leading golden determinants satisfy \(D_1=2,D_2=3-\varphi,D_n=2D_{n-1}-D_{n-2}\). Thus
\[
D_n=(n+1)-(n-1)\varphi .
\]
This is positive through rank 4, negative from rank 5, and never zero at integer rank. The conjugate determinants are all positive. The doubled form has exactly one negative direction for **every** \(n\ge5\), because there is just one negative ratio of successive leading minors in the golden summand. Neither this doubled reflection group nor the golden one can remain finite in those ranks: a finite group would preserve a positive definite form by averaging, but a second invariant form must be proportional to the first, since each reflection fixes a hyperplane perpendicular to its simple root and the graph is connected. Hence 120 is the last finite root shell of this specific Fibonacci-edge rule, not a general obstruction to other higher-rank constructions.

There is a separate exact normalizer comparison over the six packets: the Sylow-five normalizer in \(S_5\) is \(C_5\rtimes C_4\) with multiplier 2 of order four; in \(2I\), its rotation-normalizer preimage is \(\mathrm{Dic}_5\), also \(C_5\rtimes C_4\) but with multiplier \(-1\) of order two. Both act with twenty-state packet stabilizers. The latter quotients by its central involution to \(D_{10}\), exactly the type of indefinitely liftable symmetry found in the golden Fibonacci tower. This is a shared quotient law, not an embedding of the whole dicyclic group into the projective tower.

## Exact replay

```js
"use strict";
const assert=require("node:assert/strict");
const mod=(x,m)=>(x%m+m)%m,p=23;
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const parity=x=>{let n=0;for(;x;x&=x-1n)n^=1;return n;};
const squares=new Set(Array.from({length:11},(_,i)=>(i+1)**2%23));
const board=Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>j).reduce((s,j)=>s|((j!==i&&!squares.has(mod(j-i,p)))<<j),0));
const gens=[x=>mod(x+1,p),x=>2*x%p,x=>x===0?0:mod((squares.has(x)?18:9)*x**3,p)].map(f=>Array.from({length:p},(_,i)=>f(i)));
function image(A,g){
 const B=Array(p).fill(0);for(let i=0;i<p;i++)for(let m=A[i];m;m&=m-1)B[g[i]]|=1<<g[31-Math.clz32(m&-m)];return B;
}
function pivot(rows){
 const D=rows.slice(),pin=[];let k=0;
 for(let j=p-1;j>=0;j--){
  let i=k;while(i<D.length&&!(D[i]>>j&1))i++;
  if(i===D.length)continue;
  [D[k],D[i]]=[D[i],D[k]];
  for(let i=0;i<D.length;i++)if(i!==k&&(D[i]>>j&1))D[i]^=D[k];
  pin.push(j);k++;
 }
 return [D.slice(0,k),pin];
}
const [G]=pivot(board),[V,pins]=pivot(board.map(x=>x^board[0]));
assert.equal(G.length,12);assert.equal(V.length,11);
for(const g of gens){
 assert.equal(new Set(g).size,23);
 assert.equal(pivot([...G,...image(board,g)] )[0].length,12);
}
let code=[0];for(const x of G)code=[...code,...code.map(y=>x^y)];
assert.equal(Math.min(...code.filter(Boolean).map(wt)),7);
const heptads=code.filter(x=>wt(x)===7);
assert.equal(heptads.length,253);
for(const x of V)for(const y of G)assert.equal(wt(x&y)%2,0);
const ix=[];for(let i=0;i<11;i++)for(let j=i+1;j<11;j++)ix.push([i,j]);
const kap=V.map(w=>ix.reduce((s,[i,j],k)=>s|(BigInt(wt(V[i]&V[j]&w)%2)<<BigInt(k)),0n));
const wedge=D=>ix.reduce((s,[i,j],k)=>s|(BigInt(D[pins[i]]>>pins[j]&1)<<BigInt(k)),0n);
const checkK=x=>{for(const k of kap)assert.equal(parity(x&k),0);};
function rank(R){
 const basis=Array(55).fill(0n);let k=0;
 for(let x of R)for(let j=54;j>=0&&x;j--)if((x>>BigInt(j))&1n){
  if(basis[j])x^=basis[j];else{basis[j]=x;k++;break;}
 }
 return k;
}
assert.equal(rank(kap),11);
for(const g of gens)checkK(wedge(image(board,g).map((x,i)=>x^board[i])));
const key=A=>A.join(".");
const seen=new Set([key(board)]),queue=[board],dist=new Map(),closest=new Map();
for(let n=0;n<queue.length;n++){
 const A=queue[n],D=A.map((x,i)=>x^board[i]),v=D.reduce((s,x)=>s+wt(x),0)/2;
 dist.set(v,(dist.get(v)||0)+1);
 if(v<=100&&v>0)closest.set(key(A),A);
 for(const g of gens){const B=image(A,g),k=key(B);if(!seen.has(k)){seen.add(k);queue.push(B);}}
}
assert.equal(queue.length,40320);
assert.equal(Math.min(...Array.from(dist.keys()).filter(Boolean)),100);
assert.equal(closest.size,506);
assert.equal(dist.get(120),4807);
const R=[],wits=new Set(),orbits=[];
for(const [k,A] of closest)if(!wits.has(k)){
 const bag=[A],H=new Map();wits.add(k);
 for(let i=0;i<bag.length;i++){
  const C=bag[i],D=C.map((x,i)=>x^board[i]),deg=D.map(wt);
  assert.equal(deg.filter(x=>x===8).length,19);assert.equal(deg.filter(x=>x===12).length,4);
  const m=deg.reduce((s,x,j)=>s|((x===12)<<j),0);
  for(let y=m;y;y&=y-1)assert.equal(wt(D[31-Math.clz32(y&-y)]&m),1);
  const h=heptads.filter(x=>(x&m)===m);
  assert.equal(h.length,1);assert.ok(!H.has(h[0]));H.set(h[0],m);
  const x=wedge(D);checkK(x);R.push(x);
  for(const g of gens.slice(0,2)){
   const B=image(C,g),q=key(B);assert.ok(closest.has(q));
   if(!wits.has(q)){wits.add(q);bag.push(B);}
  }
 }
 assert.equal(bag.length,253);orbits.push(H);
}
assert.equal(rank(R),44);assert.equal(orbits.length,2);
for(const h of heptads)assert.equal(wt(orbits[0].get(h)&orbits[1].get(h)),1);
console.log(Object.fromEntries([...dist].sort((a,b)=>a[0]-b[0])));

let even=[0];for(const v of V)even=[...even,...even.map(y=>y^v)];
for(const x of even)assert.equal(wt(x)%4,0);
const oct=even.filter(x=>wt(x)===8),cuts=[];
const cut=(a,b)=>board.map((_,i)=>(a>>i&1)?b:(b>>i&1)?a:0);
function check(a,b){
 assert.ok(even.includes(a)&&even.includes(b));assert.equal(wt(a),8);assert.equal(wt(b),8);assert.equal(a&b,0);
 return cut(a,b);
}
const at64=check(4196943,3375280);
assert.equal(at64.reduce((s,x)=>s+wt(x),0),128);
assert.equal(pivot(board.map((x,i)=>x^at64[i]))[0].length,12);
const A=check(3410225,4441280),B=check(1312345,6979970),out=board.map((v,i)=>v^A[i]^B[i]);
assert.ok(out.every(x=>wt(x)===11));
assert.equal(pivot(out)[0].length,12);
assert.equal(out.reduce((s,x,i)=>s+wt(x^board[i]),0),176);
const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
for(const a of oct)for(const b of oct)if(a<b&&!(a&b))cuts.push(cut(a,b));
assert.equal(cuts.length,3795);
let least=100,number=0;
for(let i=0;i<cuts.length;i++)for(let j=0;j<i;j++){
 let w=0,ok=true;const A=cuts[i],B=cuts[j];
 for(let k=0;k<23;k++){const u=A[k]^B[k];if(pc(board[k]^u)!==11){ok=false;break;}w+=pc(u);}
 if(!ok||w>=200)continue;
 assert.equal(pivot(board.map((v,i)=>v^A[i]^B[i]))[0].length,12);
 number++;least=Math.min(least,w/2);
}
assert.equal(least,88);assert.equal(number,759);

const plus=([a,b],[c,d])=>[a+c,b+d];
const times=([a,b],[c,d])=>[a*c+b*d,a*d+b*c+b*d];
const neg2=([a,b])=>[-2*a,-2*b];
for(const [n,N] of [[2,20],[3,60],[4,240]]){
 const adj=Array.from({length:2*n},()=>[]);
 const edge=(a,b)=>{adj[a].push(b);adj[b].push(a);};
 edge(0,3);edge(1,2);edge(1,3);
 for(let i=1;i+1<n;i++)for(let q=0;q<2;q++)edge(2*i+q,2*(i+1)+q);
 const q=[],seen=new Set(),checks=new Map(),projected=new Set();
 for(let j=0;j<2*n;j++){const a=Array(2*n).fill(0);a[j]=1;q.push(a);seen.add(a.join());}
 for(let i=0;i<q.length;i++){
  const v=q[i],z=Array.from({length:n},(_,j)=>[v[2*j],v[2*j+1]]);
  projected.add(z.flat().join());
  let qv=[0,0];
  for(const x of z){const y=times(x,x);qv=plus(qv,plus(y,y));}
  for(let j=0;j+1<n;j++)qv=plus(qv,neg2(times(times(z[j],z[j+1]),j===0?[0,1]:[1,0])));
  const k=qv.join();checks.set(k,(checks.get(k)||0)+1);
  for(let j=0;j<2*n;j++){
   const w=v.slice();w[j]=-w[j]+adj[j].reduce((a,b)=>a+w[b],0);
   const k=w.join();if(!seen.has(k)){seen.add(k);q.push(w);}
  }
  assert.ok(q.length<=N);
 }
 assert.equal(q.length,N);assert.equal(projected.size,N);assert.equal(checks.get("2,0"),N/2);assert.equal(checks.get("2,2"),N/2);
}
console.log("Verified all doubled roots in ranks four, six and eight, and both golden shells.");
```
