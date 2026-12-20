# The 120 unsigned Paley(7) tori are point–plane nonincidences

[Riemann's 120-word face code](https://github.com/eliottcassidy2000/math/blob/b6eb1827c8af26ad2c891c7b7813c5429e5de2d1/research/riemann-paley7-unsigned-torus-face-code.md) has a second exact geometry. Its words correspond to pairs (x,f) with x a nonzero vector in F₂⁴, f a nonzero linear functional, and f(x)=1. In projective language they are point–plane **nonincidences** of PG(3,2). This is a geometry of the choices of labelled tori, not the vertex geometry of a single torus.

Each word is the union of a unique disjoint pair of labelled Fano planes. There are 30 labelled planes, split by the disjointness graph into two shores of 15. The 15×15 bipartite disjointness matrix has rank four over F₂ and has all rows and columns distinct and nonzero. For a rank factorization M=XY, the rows of X and columns of Y must consequently exhaust the two sets of 15 nonzero vectors; M=1 is the evaluation f(x)=1. The finite attestations, including the exact equality of word sets, are replayed below.

Two distinct planes on the same shore meet in one triple. Opposite shores intersect in zero or three triples according as their matrix entry is one or zero. These facts give the distance dictionary for different words (x,f),(y,g):
- If x=y or f=g, the words share eight faces and are at distance 12.
- Otherwise the overlap is 2+3·(2−f(y)−g(x)), so distances 24,18,12 correspond to respectively two, one, zero cross-evaluations equal to one.

In particular the maximum distance occurs exactly when both crossed pairs are also words, a complete 2×2 rectangle of nonincidences. Keeping only face distances enlarges symmetry: every GL₄(F₂) change of basis and duality preserves the distance dictionary. This gives a faithful group of 40,320 metric permutations, at least eight times the at-most 5,040 induced by relabelling the seven physical vertices. The intrinsic clique check below proves this is the entire metric group. The final eight-label model realizes it by permutations of the 35 face coordinates, even though not by physical vertex relabelling.

## Exact replay

```js
const T=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)T.push([i,j,k].join());
const idx=new Map(T.map((x,i)=>[x,i]));
const msk=(a,b,c)=>1n<<BigInt(idx.get([a,b,c].sort((x,y)=>x-y).join()));
const pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const F=new Set(),V=new Set();
const A=(i,j)=>[1,2,4].includes((j-i+7)%7);
function perms(P,U){
 if(U.length){for(const x of U)perms(P.concat(x),U.filter(y=>x!==y));return;}
 let f=0n,v=0n;
 for(let i=0;i<7;i++)f|=msk(P[i],P[(i+1)%7],P[(i+3)%7]);
 for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)
  if(A(P[i],P[j])===A(P[j],P[k])&&A(P[j],P[k])===A(P[k],P[i]))v|=msk(i,j,k);
 F.add(f);V.add(v);
}
perms([],[0,1,2,3,4,5,6]);
const L=[...F],G=L.map((x,i)=>L.flatMap((y,j)=>i!==j&&(x&y)===0n?[j]:[]));
const c=Array(30).fill(-1),Q=[0];c[0]=0;
for(let k=0;k<Q.length;k++)for(const j of G[Q[k]]){if(c[j]===c[Q[k]])throw Error("bipartite");if(c[j]===-1){c[j]=1-c[Q[k]];Q.push(j);}}
if(Q.length!==30 || c.filter(x=>!x).length!==15 || G.some(r=>r.length!==8))throw Error("shores");
const M=c.flatMap((x,i)=>x?[]:[G[i].reduce((z,j)=>z|(1n<<BigInt(j)),0n)]);
const MT=c.flatMap((x,i)=>!x?[]:[G[i].reduce((z,j)=>z|(1n<<BigInt(j)),0n)]);
const piv=new Map();for(let x of M)while(x){const j=x.toString(2).length;if(piv.has(j))x^=piv.get(j);else{piv.set(j,x);break;}}
if(piv.size!==4||new Set(M).size!==15||new Set(MT).size!==15||M.includes(0n)||MT.includes(0n))throw Error("linear labels");
const unions=new Set();
for(let i=0;i<30;i++)for(let j=i+1;j<30;j++){
 const n=pc(L[i]&L[j]);
 if(c[i]===c[j]?n!==1:n!==0&&n!==3)throw Error("intersection");
 if(!n){const w=L[i]|L[j];if(unions.has(w))throw Error("not unique");unions.add(w);}
}
if(V.size!==120||unions.size!==120||[...V].some(x=>!unions.has(x)))throw Error("words");
```

## The full abstract metric automorphism group has order 40,320

On the 120 words, make a graph by joining words at distance 12. Its eight-cliques split into 30 stars of the point–plane nonincidence graph and 210 other cliques. These are intrinsically distinguishable *without* any Fano-plane labels: none of the other eight-cliques meets a given star in exactly two words, whereas each nonstar meets 40 eight-cliques in exactly two. The finite check is below.

Consequently a metric automorphism acts on the 30 stars, and their overlap graph is exactly the connected bipartite nonincidence graph. This action is faithful because a word is the unique intersection of its two stars. A shore-preserving graph automorphism on points must be additive: their neighborhoods satisfy N(x+y)=N(x) △ N(y) for distinct nonzero x,y, since in F₂ evaluations add. The 15 neighborhoods distinguish points, so their symmetric differences force preservation of x+y, and setting the image of 0 to 0 gives a linear map. The plane action is then its dual. A shore switch adds at most a factor two; the exhibited duality attains it. Thus the metric group is exactly GL₄(F₂) extended by duality, of order 40,320.

Append this to the first replay. The counts include each clique's size-eight intersection with itself; the size-two check does not depend on that convention.

```js
const words=[...V],where=new Map(words.map((w,i)=>[w,i]));
const Ns=words.map(x=>words.reduce((m,y,j)=>pc(x^y)===12?m|(1n<<BigInt(j)):m,0n));
const stars=Array(30).fill(0n);
for(let i=0;i<30;i++)for(const j of G[i])stars[i]|=1n<<BigInt(where.get(L[i]|L[j]));
const K=[];
function cliques(R,P,X,n){
 if(n>8)throw Error("larger clique");
 if(!P&&!X){if(n===8)K.push(R);return;}
 if(n+pc(P)<8)return;
 let pivot=-1,score=-1;
 for(let w=P|X;w;w&=w-1n){
  const j=(w&-w).toString(2).length-1,k=pc(P&Ns[j]);
  if(k>score){score=k;pivot=j;}
 }
 for(let w=P&~Ns[pivot];w;w&=w-1n){
  const b=w&-w,j=b.toString(2).length-1;
  cliques(R|b,P&Ns[j],X&Ns[j],n+1);P^=b;X|=b;
 }
}
cliques(0n,(1n<<120n)-1n,0n,0);
if(K.length!==240||stars.some(s=>!K.includes(s)))throw Error("cliques");
for(const k of K){
 const n=K.filter(l=>pc(k&l)===2).length;
 if(n!==(stars.includes(k)?0:40))throw Error("intrinsic stars");
}
```

## The eighth label realizes the full group on the 35 face coordinates

Adjoin a formal vertex ∞. Identify a triple T with the unordered partition
`{T∪{∞}, complement}` of the eight labels into two four-sets. There are 35 such partitions, and one block always contains ∞, so this is a bijection.

A labelled Fano plane on the seven labels identifies them with the nonzero vectors of F₂³; put ∞ at zero. Its seven lines, under the bijection, are exactly the seven splits into parallel affine hyperplanes, one split for each nonzero linear functional. Any permutation of the eight labels transports this affine cube structure. Even when ∞ moves, translating the transported cube to put ∞ at zero does not change its set of parallel-hyperplane splits. Thus S₈ permutes the thirty seven-coordinate plane words, preserves disjointness, and acts on their 120 unions by coordinate permutations.

This action on the 120 words is faithful: it is transitive because its S₇ subgroup already is, and any nontrivial kernel in S₈ contains A₈ (the usual simplicity of A₈ and trivial center of S₈), which would make the orbits have size at most two. Its order is already 40,320, the intrinsic metric upper bound proved above. Therefore **abstract metric symmetry and full face-coordinate symmetry coincide**, both S₈. The physically named seven-vertex permutations form the point stabilizer of ∞, of index eight. Retaining which label was adjoined removes exactly the otherwise invisible extra symmetry.
