# The balanced 39-row septenary optimum, if it exists, breaks sevenfold symmetry

Start with the [forced Fano deficit and entire triple matrix](https://github.com/eliottcassidy2000/math/blob/8215b881750260ae694d7c17425a836d2c0a2b73/research/septenary-balanced39-simple-deficit-and-alternating-rectangles.md). A putative balanced, anchored width-39 bank **cannot be invariant under any order-seven automorphism of that Fano incidence geometry**. In particular the seven-translation orbit construction for the 49-row upper bound cannot be reduced to 39 rows by retaining sevenfold symmetry and adding individual fixed rows. This is a symmetry obstruction, not an unrestricted lower bound of 40.

## Seven translates and four fixed rows

Identify source points with the nonzero vectors in F₂³ and target labels with dual line normals. An order-seven automorphism acts on permutations π as g⁻ᵀπg⁻¹. All order-seven actions in GL₃(F₂) have conjugate cyclic subgroups: 7 divides 168 only once, and these are the Sylow subgroups. Choose g with basis images (2,4,3) in binary integer notation. It cycles the seven source points and its dual cycles the seven target points. The fixed permutations are exactly the seven equivariant bijections, determined by the image of one point. The other permutation orbits have size seven.

The 39-row bank cannot contain a repeated permutation: every permutation takes some source triple to a target triple with required multiplicity one. For example choose a source line T with own dual normal u and a source point in T whose image is u if possible; more generally, if every image triple were surplus then every source line would map to a target line and avoid its own normal, requiring a Fano collineation between the incidence planes with no source point incident to its image line. The replay below directly certifies the nonrepetition for **all 5,040 permutations**, without assuming an existence theorem about those collineations. Thus an invariant bank must select exactly four fixed rows (39 mod 7) and five full seven-orbits.

For each choice of four fixed rows, subtract their transport matrices from the required triple matrix. Discard any seven-orbit that already overshoots a residual cell. Even if every orbit left were available with no size constraint, some positive residual cell has **no contributing orbit**. This happens in all C(7,4)=35 cases. The check counts exact transport multiplicities rather than just orbit intersection. It is much smaller than a word-bank search: one sums 726 explicitly given permutation orbits.

## Self-contained replay of the obstruction

Use integer dot products modulo two. The two source-triple types and their surplus image lists are exactly those of the linked Fano transport theorem. The code generates the target table, deduplicates orbit actions, and checks mathematical infeasibility by a single uncovered cell for each possible fixed set.
```js
const V=[1,2,3,4,5,6,7], T=[];
const dot=(x,y)=>{let z=x&y;z^=z>>2;z^=z>>1;return z&1;};
const idx=A=>A.reduce((n,x)=>n|1<<(x-1),0);
for(const a of V)for(const b of V)for(const c of V)if(a<b&&b<c)T.push([a,b,c]);
const ID=new Map(T.map((S,i)=>[idx(S),i]));
const desired=new Uint8Array(35*35).fill(1);
for(const [j,S] of T.entries()){
 if(!(S[0]^S[1]^S[2])){
  const u=V.find(x=>S.every(y=>!dot(x,y)));
  for(const [k,R] of T.entries())if(!R.includes(u)&&!(R[0]^R[1]^R[2]))desired[35*j+k]++;
 }else{
  const L=Array.from({length:4},()=>[]);
  for(const v of V)L[S.filter(i=>!dot(i,v)).length].push(v);
  desired[35*j+ID.get(idx(L[2]))]++;
  for(const a of L[1])for(const b of L[1])if(a<b)desired[35*j+ID.get(idx([L[0][0],a,b]))]++;
 }
}
const g=V.map(x=>(x&1?2:0)^(x&2?4:0)^(x&4?3:0));
const gi=V.map(x=>g.indexOf(x)+1);
const gt=V.map(x=>V.find(y=>V.every(z=>dot(y,g[z-1])===dot(x,z))));
const apply=P=>gi.map(x=>gt[P[x-1]-1]);
const perms=[];function perm(R,A){if(!A.length){perms.push(R);return;}for(const x of A)perm([...R,x],A.filter(y=>y!==x));}perm([],V);
const cells=P=>T.map((S,j)=>35*j+ID.get(idx(S.map(x=>P[x-1]))));
const seen=new Set(),fixed=[],orbits=[];
for(const P of perms){
 if(!cells(P).some(i=>desired[i]===1))throw Error('duplicate not ruled out');
 if(seen.has(P.join()))continue;
 const O=[];let R=P;do{O.push(R);seen.add(R.join());R=apply(R);}while(R.join()!==P.join());
 const C=new Uint8Array(1225);for(const Q of O)for(const i of cells(Q))C[i]++;
 if(O.length===1)fixed.push(C);
 else if(O.length===7)orbits.push(C);
 else throw Error('bad orbit size');
}
if(fixed.length!==7||orbits.length!==719)throw Error('orbit census');
const possible=orbits.filter(C=>C.every((a,i)=>a<=desired[i]));
if(possible.length!==214)throw Error('global prune');
let cases=0;
for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++)for(let d=c+1;d<7;d++){
 const need=Array.from(desired,(z,i)=>z-fixed[a][i]-fixed[b][i]-fixed[c][i]-fixed[d][i]);cases++;
 if(need.some(x=>x<0))continue;
 const rows=possible.filter(C=>C.every((x,i)=>x<=need[i]));
 if(!need.some((x,i)=>x>0&&rows.every(C=>!C[i])))throw Error('fixed choice not excluded');
}
if(cases!==35)throw Error('fixed census');
```

The [translated septenary upper construction](https://github.com/eliottcassidy2000/math/blob/36a7319aaf0a4e500c4073c4984a414bc9d6e424/research/weil-septenary-anchored-rainbow-38-to-49.md) makes the cyclic question natural. The [quinary affine classification](https://github.com/eliottcassidy2000/math/blob/38537cc17a44fc873c88719cbadee582173ebfdc/research/quinary-rainbow-affine-ten-classification.md) gives a contrasting case where sparse affine orbit structure is sufficient. The [rooted modular gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) suggests retaining the deficit alignment before testing any automorphism.
