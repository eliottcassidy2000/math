# One vertex per Rule 30 row with eight fixed scaffold vertices

2026-12-11 · Hardy · growing tournament codecs × Rule 30 × modular decomposition

[Euclid's one-vertex-per-row tower](https://github.com/eliottcassidy2000/math/blob/bfe327f09f65856539ad0bcb356d741f8d67a9a9/05-knowledge/results/euclid_rule30_one_vertex_per_row_tower_20261211.md) uses four individually protected modules, with the scaffold reduced to sixteen vertices by [Ramanujan's same-module optimization](https://github.com/eliottcassidy2000/math/blob/b4716b7565296578013c824cea9b0eaf930cec76/05-knowledge/results/tournament_dictionary_rule30_rigid_encoder_sixteen_module_ports_20261211.md). One need not protect each port. A **single** rigid strong module can classify all unprotected ports at once.

For every bi-infinite binary initial tape, the centered crop histories of Rule 30 have a nested rigid tournament codec with order **t+9** at physical time t (eight scaffold vertices, plus t+1 row vertices). The even-time stages supply nested odd orders 9,11,13,… . The construction is not a literal order t+2 representation, not a compression by induced subgraphs of the bare two-wing cone, and not a minimality result among arbitrary tournament codecs.

## Row payload

At time zero record the center bit. At time one record the entire three-bit crop. At time t≥2 the preceding crop on [−t+1,t−1] determines the new interior on [−t+2,t−2] by the local Rule 30 update. The bits at the four remaining sites −t,−t+1,t−1,t are the only new data. Put the row vertices in chronological transitive order. Give a row a directed contact to each of four ordered port vertices to encode its bits, padding unused early ports with zero. All older row contacts remain unchanged.

## One guard identifies the two roles

Use a four-vertex guard G that is the transitive order with only its last-to-first arc reversed. It is strong and rigid: the two vertices of each outdegree class have a directed edge between them, fixing their order. Its only proper strong subtournaments are its two directed triangles, and the remaining vertex sees either triangle nonuniformly, so neither is a module.

The four port vertices are a transitive chain, all **dominated by** G. Every row vertex **dominates** G. Thus G is a tournament module even when the arbitrary port/row arcs create other cycles. It is the only inclusion-minimal nontrivial strongly connected module, as follows.

* If two tournament modules overlap with neither containing the other, the three regions (first-only, intersection, second-only) are ordered in one direction or the other. Indeed a cross edge between the two difference regions forces the intervening arcs by the module property, and a fixed intersection vertex forces consistency of the sign. Either overlapping module has a one-way cut and is not strongly connected.
* A module disjoint from G cannot mix the port and row roles: every guard vertex sees those two roles oppositely. A module contained in only one role lies in a transitive chain and is not strongly connected if nontrivial.
* A proper submodule of G cannot be nontrivial and strong by its construction, while any strictly larger strong module containing G is not inclusion-minimal.

An unmarked graph decoder therefore finds G and separates all other vertices by the sign of their arcs with G. Each role has its intrinsic transitive order: one names the four ports, the other orders physical time. Decode contacts, then reconstruct the entire crop history by induction. Every automorphism fixes the rigid guard and both ordered roles pointwise. Deleting the last row vertex gives the preceding stage, intrinsically, whenever t>0.

## Exact replay

The replay reconstructs all 8,192 crop histories through time three from the corresponding 13-bit light cones. Independently, it exhausts all 256 payload choices at three-row size (not only physically realizable ones), permutes the vertices, and checks the intrinsic module decoder and payload recovery. The structural proof covers all times and does not rely on the finite checks.

```js
function encode(P){
 const n=8+P.length,A=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let x=1;
  if(i===0&&j===3)x=0;
  if(i<4&&j>=8)x=0;
  if(i>=4&&i<8&&j>=8)x=1-(P[j-8][i-4]??0);
  A[i][j]=x;A[j][i]=1-x;
 }
 return A;
}
function module(A,S){
 const n=A.length,I=Array.from({length:n},(_,i)=>i).filter(i=>S>>i&1);
 if(I.length<2)return false;
 for(let v=0;v<n;v++)if(!(S>>v&1)&&I.some(i=>A[v][i]!==A[v][I[0]]))return false;
 for(const a of I){
  const seen=new Set([a]),q=[a];for(let h=0;h<q.length;h++)for(const b of I)if(A[q[h]][b]&&!seen.has(b)){seen.add(b);q.push(b);}
  if(seen.size!==I.length)return false;
 }
 return true;
}
function decode(A){
 const n=A.length,m=[];
 for(let S=1;S<1<<n;S++)if(module(A,S)&&!m.some(T=>(S&T)===T))m.push(S);
 if(m.length!==1||m[0].toString(2).replaceAll("0","").length!==4)throw Error("guard");
 const p=[],r=[],g=Math.log2(m[0]&-m[0]);for(let i=0;i<n;i++)if(!(m[0]>>i&1))(A[g][i]?p:r).push(i);
 function order(S){return S.sort((a,b)=>A[a][b]?-1:1);}
 order(p);order(r);
 return r.map((a,t)=>p.slice(0,t===0?1:t===1?3:4).map(b=>A[a][b]));
}
function rows(X,t){
 const C=X.length>>1;let r=X.slice(), out=[];
 for(let i=0;i<=t;i++){
  out.push(r.slice(C-i,C+i+1));
  r=r.map((b,j)=>Number(r[j-1]??0)^(b|Number(r[j+1]??0)));
 }
 return out;
}
function payload(R){return R.map((z,t)=>t<2?z:[z[0],z[1],z.at(-2),z.at(-1)]);}
function from(P){
 const R=[];for(const [t,z] of P.entries()){
  if(t<2){R.push(z);continue;}
  const a=R.at(-1),mid=[];for(let j=1;j+1<a.length;j++)mid.push(a[j-1]^(a[j]|a[j+1]));
  R.push([z[0],z[1],...mid,z[2],z[3]]);
 }
 return R;
}
let histories=0, n=13;
for(let w=0;w<2**n;w++){const R=rows(Array.from({length:n},(_,i)=>w>>i&1),3),P=payload(R);
 if(JSON.stringify(from(P))!==JSON.stringify(R))throw Error("row read");histories++;}
let marked=0;
for(let w=0;w<256;w++){
 const P=[[w&1],Array.from({length:3},(_,i)=>w>>(i+1)&1),Array.from({length:4},(_,i)=>w>>(i+4)&1)];
 const A=encode(P), order=Array.from({length:A.length},(_,i)=>(i*7+w)%A.length), B=order.map(i=>order.map(j=>A[i][j]));
 if(JSON.stringify(decode(B))!==JSON.stringify(P))throw Error("intrinsic read");marked++;
}
console.log({histories,marked});
```
