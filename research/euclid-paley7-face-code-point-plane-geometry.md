# The 120 unsigned Paley(7) tori are point–plane nonincidences

[Riemann's 120-word face code](https://github.com/eliottcassidy2000/math/blob/b6eb1827c8af26ad2c891c7b7813c5429e5de2d1/research/riemann-paley7-unsigned-torus-face-code.md) has a second exact geometry. Its words correspond to pairs (x,f) with x a nonzero vector in F₂⁴, f a nonzero linear functional, and f(x)=1. In projective language they are point–plane **nonincidences** of PG(3,2). This is a geometry of the choices of labelled tori, not the vertex geometry of a single torus.

Each word is the union of a unique disjoint pair of labelled Fano planes. There are 30 labelled planes, split by the disjointness graph into two shores of 15. The 15×15 bipartite disjointness matrix has rank four over F₂ and has all rows and columns distinct and nonzero. For a rank factorization M=XY, the rows of X and columns of Y must consequently exhaust the two sets of 15 nonzero vectors; M=1 is the evaluation f(x)=1. The finite attestations, including the exact equality of word sets, are replayed below.

Two distinct planes on the same shore meet in one triple. Opposite shores intersect in zero or three triples according as their matrix entry is one or zero. These facts give the distance dictionary for different words (x,f),(y,g):
- If x=y or f=g, the words share eight faces and are at distance 12.
- Otherwise the overlap is 2+3·(2−f(y)−g(x)), so distances 24,18,12 correspond to respectively two, one, zero cross-evaluations equal to one.

In particular the maximum distance occurs exactly when both crossed pairs are also words, a complete 2×2 rectangle of nonincidences. Keeping only face distances enlarges symmetry: every GL₄(F₂) change of basis and duality preserves the distance dictionary. This gives a faithful group of 40,320 metric permutations, at least eight times the at-most 5,040 induced by relabelling the seven physical vertices. We do not claim that this is the entire metric automorphism group, nor that such permutations preserve the individual triple coordinates.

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
