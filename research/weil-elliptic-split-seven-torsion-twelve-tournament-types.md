# Twelve tournament types on split elliptic seven-torsion

[Euler's ramified three-torsion example](https://github.com/eliottcassidy2000/math/blob/1030b86f48e44a94a663cfc00f9caf8c17e15c42/research/euler-elliptic-three-torsion-tournament-automorphism-center.md) gains a new center after ordinary Aut. On split seven-torsion, [Lagrange's unmarked witness](https://github.com/eliottcassidy2000/math/blob/caa367cf3d7a7dfbaea149ee18b689a8c447187e/research/lagrange-elliptic-seven-torsion-tournament-native-tower-wire-cut.md) realizes exactly the translations and the specified order-three curve symmetry. Here the entire family is classified: there are **12 tournament isomorphism types**, ten of which have this same intrinsic group and the same ordinary tower. The other two types have different group orders.

## The 49 vertices and an intrinsic certificate

Use the equianharmonic complex elliptic curve C/Z[ω], with ω²+ω+1=0. Its geometric seven-torsion is the additive group of Z[ω]/7, split as F₇×F₇ by the roots 2 and 4. The curve's order-three multiplication acts as A=diag(2,4). Here only this curve symmetry is specified, not the entire automorphism group of the curve (inversion is deliberately not kept).

In the two split coordinates, give x→y when y−x lies in the following connection set, encoded as a+7b for (a,b):

    1,2,4,7,28,14,48,26,38,9,32,15,10,34,19,11,29,16,12,31,20,13,33,17.

It contains one of every pair {v,−v}, and it is a union of A-orbits. Thus V⋊⟨A⟩, of order 147, acts by directed symmetries. Root at 0 and repeatedly split vertices by their outgoing degrees into each existing color class. The number of classes evolves as 2,3,11,17; there are exactly the root and the sixteen three-element A-orbits. The class of (1,0) has size three. Root also at (1,0): the same invariant refinement has 3,6,41,49 classes, so fixing both roots leaves no automorphism. Consequently the full tournament stabilizer of 0 has order exactly three. No names on the axes are needed for this certificate.

The first replay covers all 256 connection sets respecting A. The same elementary certificate establishes full group order 147 in 240 of them. The sixteen remaining sets have orders 441 and 37822859361, eight of each, by the supplementary exact stabilizer search (root at zero, test each candidate image in its refinement class, and multiply the resulting orbit sizes along the stabilizer chain). To pass from named connection sets to abstract tournament types, use the ordinary tower below. Its monomial linear normalizer partitions the 256 masks into two orbits of size eight and ten orbits of size 24. The size-eight orbits have exceptional group orders and cannot meet one another or the others under any isomorphism. In the order-147 cases an isomorphism conjugates the same subgroup G of Sym(V) to itself and therefore preserves its characteristic translation group. A permutation normalizing the regular translations is affine: conjugation gives a linear map and the image of zero gives the translation part. Its linear part normalizes A, hence is monomial. Thus no further merging is possible and there are exactly twelve types.

## The actual ordinary automorphism step

Let a faithful subgroup C of GL(V) have order prime to 7 and zero fixed vectors. In G=V⋊C, V is the unique Sylow 7 subgroup and hence characteristic. An automorphism gives a linear map on V that must conjugate C to itself, because its action on G/V must respect conjugation on V. Subtract that induced linear map; what remains changes the complement by a cocycle. Averaging the cocycle over C shows it equals c↦(1−c)v for a unique v, so this residual map is conjugation by a translation. Conversely each normalizing linear map and each translation gives an automorphism. Thus Aut(G)=V⋊N_GL(V)(C), realized by the ordinary computation, not a marked subgroup.

For C=⟨A⟩ the normalizer consists of the monomial matrices: preserving or inverting A amounts to preserving or swapping its two eigenlines. Let B be this monomial group, of order 72. It normalizes only itself in GL₂(F₇): its action on projective points has a unique two-element orbit (the two axes), while the six non-axis lines form the other orbit. A normalizer must preserve the unique two-element orbit and is therefore monomial. The group V⋊B has trivial center and its next ordinary automorphisms are all inner. The first complete rung of the witness tournament's automorphism group is therefore

    V⋊C₃  →  V⋊((C₆×C₆)⋊C₂),       orders 147 → 3528.

## Which information is missing from the larger rung?

Keep the two affine axis foliations and their Paley orientations. Inside the complete rung, the stabilizer of the ordered oriented pair is the subgroup V⋊(C₃×C₃) of order 441. Forgetting signs and order gives eight possible ordered signed frames. The quotient acting on them is the dihedral group of order eight: the swap interchanges the two orientation flips. Thus even this small mark is not three independent commuting involutions. Separately, inside the subgroup preserving the ordered signed axes, the original single CM rotation is the correlated multiplier subgroup (a,a^(-1)); the two axis orientations alone do not enforce that correlation.

This applies the [paper's distinction between an available label and the data a model retains](https://arxiv.org/pdf/2612.21913v1) to a finite exact example. Compare [Gauss's one-eigenline Paley step](https://github.com/eliottcassidy2000/math/blob/83fe97656690767ae982ab9d269a673d58dbf629/research/gauss-elliptic-paley-first-ordinary-automorphism-rung.md). The full two-axis group and its signed frames give precise counts, not a claim about the survey's tensor prices or an arbitrary elliptic-curve or automorphism-tower theorem.

```js
function find(){
 const n=49,V=Array.from({length:n},(_,i)=>[i%7,Math.floor(i/7)]),key=(x,y)=>(x+7)%7+7*((y+7)%7), rot=i=>key(2*V[i][0]%7,4*V[i][1]%7),neg=i=>key(-V[i][0],-V[i][1]);
 const O=[],used=new Set([0]);
 for(let i=1;i<n;i++)if(!used.has(i)){const a=[i,rot(i),rot(rot(i))];O.push(a);for(const j of a){used.add(j);used.add(neg(j));}}
 function refine(A,seeds){
  let C=Array(n).fill(0);seeds.forEach((v,i)=>C[v]=i+1);let ranks=new Set(C).size,history=[ranks];
  while(ranks<n){
   const id=new Map(),D=C.map((t,x)=>{const a=Array(ranks).fill(0);for(let y=0;y<n;y++)if(A[x][y])a[C[y]]++;const s=[t,...a].join();if(!id.has(s))id.set(s,id.size);return id.get(s);});
   if(id.size===ranks)break;ranks=id.size;C=D;history.push(ranks);
  }
  return {C,ranks,history};
 }
 let passes=[];
 for(let m=0;m<256;m++){
  const S=new Set(O.flatMap((a,j)=>(m>>j&1)?a.map(neg):a)),A=V.map(([a,b])=>V.map(([c,d])=>S.has(key(c-a,d-b))));
  const F=refine(A,[0]);if(F.ranks!==17)continue;
  let w=1;for(;w<n;w++){const r=refine(A,[0,w]);if(r.ranks===49){passes.push({m,w,H:F.history,H2:r.history,S:[...S]});break;}}
 }
 return {O,passes};
}
const primary=find();
if(primary.passes.length!==240||JSON.stringify(primary.passes[0].H2)!=="[3,6,41,49]")throw Error("primary order");
const other=Array.from({length:256},(_,i)=>i).filter(i=>!primary.passes.some(x=>x.m===i));
const secondary=(function find(masks){
 const n=49,V=Array.from({length:n},(_,i)=>[i%7,Math.floor(i/7)]),key=(x,y)=>(x+7)%7+7*((y+7)%7), rot=i=>key(2*V[i][0]%7,4*V[i][1]%7),neg=i=>key(-V[i][0],-V[i][1]);
 const O=[],used=new Set([0]);
 for(let i=1;i<n;i++)if(!used.has(i)){const a=[i,rot(i),rot(rot(i))];O.push(a);for(const j of a){used.add(j);used.add(neg(j));}}
 function refine(A,seeds){
  let C=Array(n).fill(0);seeds.forEach((v,i)=>C[v]=i+1);let ranks=new Set(C).size,history=[ranks];
  while(ranks<n){
   const id=new Map(),D=C.map((t,x)=>{const a=Array(ranks).fill(0);for(let y=0;y<n;y++)if(A[x][y])a[C[y]]++;const s=[t,...a].join();if(!id.has(s))id.set(s,id.size);return id.get(s);});
   if(id.size===ranks)break;ranks=id.size;C=D;history.push(ranks);
  }
  return {C,ranks,history};
 }

 function colors(A,seeds){
   let C=Array(n).fill(0);seeds.forEach((v,i)=>C[v]=i+1);let r=new Set(C).size;
   while(r<n){
    const S=C.map((x,i)=>{const q=Array(r).fill(0);for(let j=0;j<n;j++)if(A[i][j])q[C[j]]++;return [x,...q].join(",");});
    const L=[...new Set(S)].sort(),D=S.map(x=>L.indexOf(x));
    if(L.length===r)return D;C=D;r=L.length;
   }return C;
 }
 function order(A){
  let work=0;
  function iso(X,Y){
   if(++work>1e6)throw Error("cap");
   const P=colors(A,X),Q=colors(A,Y),M=[],N=[];
   for(let i=0;i<n;i++){(M[P[i]]??=[]).push(i);(N[Q[i]]??=[]).push(i);}
   if(M.length!==N.length||M.some((v,i)=>v.length!==N[i].length))return false;
   const L=M.filter(x=>x.length>1).sort((a,b)=>a.length-b.length);
   if(!L.length){const s=P.map(i=>N[i][0]);return A.every((r,i)=>r.every((v,j)=>v===A[s[i]][s[j]]));}
   const x=L[0][0];return N[P[x]].some(y=>iso([...X,x],[...Y,y]));
  }
  const S=[0],sizes=[];let value=49n;
  while(true){const C=colors(A,S),Q=[];for(let i=0;i<n;i++)(Q[C[i]]??=[]).push(i);
   const W=Q.filter(v=>v.length>1).sort((a,b)=>a.length-b.length)[0];
   if(!W)break;const a=W[0],r=W.filter(b=>b===a||iso([...S,a],[...S,b])).length;
   sizes.push(r);value*=BigInt(r);S.push(a);
  }
  return {value:String(value),work,sizes};
 }
 let out=[];
 for(const m of masks){
  const S=new Set(O.flatMap((a,j)=>(m>>j&1)?a.map(neg):a)),A=V.map(([a,b])=>V.map(([c,d])=>S.has(key(c-a,d-b))));
  out.push({m,...order(A)});
 }
 return out;
})(other);
if(secondary.filter(x=>x.value==="441").length!==8||secondary.filter(x=>x.value==="37822859361").length!==8)throw Error("secondary orders");
function orbit(){
 const n=49,V=Array.from({length:n},(_,i)=>[i%7,Math.floor(i/7)]),key=(x,y)=>(x+7)%7+7*((y+7)%7),rot=i=>key(2*V[i][0]%7,4*V[i][1]%7),neg=i=>key(-V[i][0],-V[i][1]);
 const O=[],used=new Set([0]);for(let i=1;i<n;i++)if(!used.has(i)){let a=[i,rot(i),rot(rot(i))];O.push(a);for(const j of a){used.add(j);used.add(neg(j));}}
 const canon=S=>S.slice().sort((a,b)=>a-b).join(),D=new Map(),seen=new Set();
 for(let m=0;m<256;m++)D.set(canon(O.flatMap((a,j)=>m>>j&1?a.map(neg):a)),m);
 let ans=[];
 for(const [s,m] of D){if(seen.has(m))continue;
  const S=s.split(",").map(Number),R=new Set();
  for(let a=1;a<7;a++)for(let b=1;b<7;b++)for(let swap=0;swap<2;swap++){
   const z=D.get(canon(S.map(i=>key(a*V[i][swap]%7,b*V[i][1-swap]%7))));if(z===undefined)throw Error("normalizer");
   R.add(z);seen.add(z);
  }
  ans.push([m,[...R].sort((a,b)=>a-b)]);
 }
 return ans;
}
const types=orbit(), C=new Map(secondary.map(x=>[x.m,x.value]));
if(JSON.stringify(types.map(([m,S])=>[m,S.length,C.get(m)??"147"]))!==JSON.stringify([[0,8,"37822859361"],[2,8,"441"],[4,24,"147"],[5,24,"147"],[6,24,"147"],[7,24,"147"],[20,24,"147"],[21,24,"147"],[22,24,"147"],[23,24,"147"],[28,24,"147"],[29,24,"147"]]))throw Error("types");
```
