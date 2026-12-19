# Every quartic-725 augmentation of K3,4 is a subgraph of one path augmentation

Over the discriminant-725 quartic, start with K₃,₄ on fixed shores. A graph obtained by adding edges within either shore admits signed integral bond-unit charges **if and only if** the three-vertex shore remains independent and the added graph on the four-vertex shore is a subgraph of a P₄. In particular the maximum is *three* added edges (one path), versus Euler's [four added edges for K₂,₅](https://github.com/eliottcassidy2000/math/blob/4372a2a788120bad833ec2b182c936cda847c4e2/research/quartic-725-k25-leaf-edge-augmentation.md) over the same field and on the same total number of vertices.

## Keep the labels through the unit menu

Use the [normalized complete bipartite search](https://github.com/eliottcassidy2000/math/blob/2f27e7b3d7625b7aac0c138e13fe7e08013107ba/research/quartic-725-complete-bipartite-bond-unit-classification.md) with a=3,b=4 and the [complete 162-value menu](https://github.com/eliottcassidy2000/math/blob/d9b4a13ca66fd6b41e82349c8a2013ec7fdc2356/research/lenstra-discriminant-725-exact-ten-and-affine-packs.md). There are 3013 possible larger multisets after tests with the first normalized small vertex. After adding the other two charges, exactly 13 ordered-small/multiset-large banks remain. Seven have the small shore all ones, and six have a uniform large shore. These counts fix the first small charge to 1; they do not identify by all field symmetries.

Every already mixed bond remains. A newly connected pure proper subset on one shore has mixed and connected complement, so its sum must be a unit. A full pure shore needs a unit test only when both pure shores become connected. Every surviving assignment has all three small-shore pair sums nonunits; hence **no** small-shore edge can be inserted. On the other shore a connected pure subset of size two or three is the only additional test. The classification checks these sums before closing under label permutations, rather than forgetting which triples became connected.

Exactly 34 labeled patterns survive: 1 with no edges, 6 with one edge, 15 with two edges, and 12 with three edges. The 12 are precisely the labeled paths on four vertices, and are inclusion-maximal. A witness for those paths uses three ones on the small shore and the four coefficients below in path order:
```
(-1,-1,0,0), (2,-2,-2,1), (-2,0,1,0), (-2,3,1,-1).
```
The four entries sum to −3. In the natural basis (1,t,t²,t³), their consecutive pairs and triples have norms ±1. The four-entry sum is *not* a unit, but does not need to be: the complement is the independent three-vertex shore. This full-versus-proper distinction is essential.

## Exact replay

Append to the [exceptional-menu verifier](https://github.com/eliottcassidy2000/math/blob/d9b4a13ca66fd6b41e82349c8a2013ec7fdc2356/research/lenstra-discriminant-725-exact-ten-and-affine-packs.md) immediately after generating U, before its clique code. The final assertion verifies all 512 labeled within-shore edge patterns by the normalized banks.
```js
const V=U.map(v=>v.map(z=>-z)),add=(a,b)=>a.map((x,i)=>x+b[i]), neg=a=>a.map(x=>-x);
const memo=new Map();function ok(v){const k=key(v);if(!memo.has(k))memo.set(k,unit(v));return memo.get(k)}
function pairs(n){const P=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)P.push([i,j]);return P}
function structs(n){const P=pairs(n),out=[];for(let e=0;e<1<<P.length;e++){const a=Array(n).fill(0);P.forEach(([i,j],k)=>{if(e>>k&1){a[i]|=1<<j;a[j]|=1<<i;}});
 const rs=[];for(let S=1;S<1<<n;S++){let seen=S&-S,b=seen;while(b){const w=b&-b;b^=w;const z=a[31-Math.clz32(w)]&S&~seen;seen|=z;b|=z;}if(seen===S)rs.push(S);}
 out.push(rs);
 }return out}
const SA=structs(3),SB=structs(4);
function perms(x){if(x.length===0)return [[]];return x.flatMap((v,i)=>perms(x.filter((_,j)=>i!==j)).map(r=>[v,...r]));}
const PA=perms([0,1,2]),PB=perms([0,1,2,3]);
function mk(n,ps){const E=pairs(n),K=new Map(E.map(([i,j],k)=>[i*n+j,k]));return Array.from({length:1<<E.length},(_,e)=>ps.map(p=>E.reduce((s,[i,j],k)=>{if(!(e>>k&1))return s;const a=Math.min(p[i],p[j]),b=Math.max(p[i],p[j]);return s | 1<<K.get(a*n+b)},0)))}
const MA=mk(3,PA),MB=mk(4,PB),goodPairs=new Set(),W=[];let fronts=0,banks=0,smallUniform=0,largeUniform=0;
function pure(L,S){
 const As=SA.map((fam,e)=>fam.filter(m=>m!==7).every(m=>ok(L[m]))?e:-1).filter(x=>x>=0);
 const Bs=SB.map((fam,e)=>fam.filter(m=>m!==15).every(m=>ok(S[m]))?e:-1).filter(x=>x>=0);
 for(const a of As)for(const b of Bs){if(SA[a].includes(7)&&SB[b].includes(15)&&!ok(S[15]))continue;
 for(const c of MA[a])for(const d of MB[b]) goodPairs.add((c<<6)|d);}
}
function test(S){
 fronts++;
 const Q=S.slice(1,-1),s=S.at(-1),good=x=>ok(x)&&Q.every(y=>ok(add(x,y)));
 for(const x of V.map(x=>mul(W[0],x)).filter(good)){
  const z=neg(add(add(O,x),s));if(!good(z))continue;
  banks++;
  if(key(x)===key(O)&&key(z)===key(O))smallUniform++;
  else if(W.every(v=>key(v)===key(W[0])))largeUniform++;
  else throw Error('neither shore uniform');
  pure([Z,O,x,add(O,x),z,add(O,z),add(x,z),add(add(O,x),z)],S);
 }
}
function visit(start,S){if(W.length===4){test(S);return;}for(let i=start;i<V.length;i++){
  const T=S.map(x=>add(x,V[i]));
  if((W.length===3?T.slice(0,-1):T).every(x=>ok(add(O,x)))){
   W.push(V[i]);visit(i,S.concat(T));W.pop();
  }
}}
visit(0,[Z]);
const max=[...goodPairs].filter(a=>![...goodPairs].some(b=>a!==b&&(a&b)===a));
const counts={};for(const x of goodPairs){const a=x>>6,b=x&63;const k=String([a.toString(2).replace(/0/g,'').length,b.toString(2).replace(/0/g,'').length]);counts[k]=(counts[k]??0)+1;}
if(fronts!==3013||banks!==13||smallUniform!==7||largeUniform!==6||goodPairs.size!==34||max.length!==12||max.some(x=>x>>6||Math.min(...MB[x&63])!==13))throw Error('augmentation census');
```

The [K₃,₄ integral cubic](https://github.com/eliottcassidy2000/math/blob/2ea2c7936a3ae01f8d8a02ac01220dfe17a571a5/research/k33-k34-sharp-cubic-bond-units-one-frobenius-exception.md) distinguishes arithmetic degree from the number of permissible attachments; [the Petersen seam menu](https://github.com/eliottcassidy2000/math/blob/581b406b1371e3e57f31d0fc111d2b23cba14e64/research/graphic-charge-false-twin-exterior-rank-gap.md) motivates asking when an old disconnected sum becomes a real test. The comparison stays in one fixed field and does not supply global Frobenius descent.
