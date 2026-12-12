# Exact-one ternary triangle palettes: Fourier modes are signed direction components

This is a linear-algebra dictionary for the #151 ternary Cayley program, not a new Boolean coloring theorem. Among other things it reduces the 648-edge, 864-equation real exact-one system for the connected degree-16 example to **72** free real parameters. The existing 218–225 red budget interval for that graph is unchanged.

## The dictionary

Let S be any set of projectively distinct step directions in V=F3^r, with chosen representatives s_i. Write f_s(x) for the real weight on the undirected edge {x,x+s}, and impose sum 1 on every triangle. The constant 1/3 weighting is one solution. Subtract it, and expand in Fourier modes χ(x)=ω^(h(x)), where ω is a primitive cube root and h is a linear form.

For each nonzero h:

1. Keep exactly those direction labels i with h(s_i) ≠ 0. The pure triangles have killed every other Fourier coefficient.
2. For every mixed direction triple with signed representatives ε_i s_i summing to zero, join its surviving labels pairwise with edge sign ε_i ε_j. Keep parallel constraints if present. Isolated labels count as components.
3. A connected component contributes one complex parameter if every cycle has positive sign product, otherwise zero.

The real affine dimension is the sum of these component counts over all nonzero h. Equivalently take projective forms [h] and double the sum. A prescribed period subgroup simply restricts h to the forms killing it. Thus the full triangle/edge incidence rank can be computed with only ternary dot products and signed graph traversals. No graph-coloring search is involved.

### Proof

Take a pure triangle through x with oriented step s. In mode h, its centered edge sum is F_s(1+χ(s)+χ(s)^2). This is zero automatically for χ(s)≠1, and otherwise requires F_s=0. It also kills the entire trivial mode.

Now write a mixed relation as u+v=w, letting u,v,w be signed steps. Reversal gives F_{-s}=χ(s)^(-1) F_s. The two triangle translation families are {x,x+u,x+w} and {x,x+v,x+w}. Put A=χ(u), B=χ(v). The equations are

    F_u + A F_v + F_w = 0,
    B F_u + F_v + F_w = 0.

For a surviving direction use Q_s=F_s/(1−χ(s)), which satisfies Q_{-s}=−Q_s. If A and B differ from 1, subtraction equates Q_u and Q_v, then substitution makes Q_w their negative when AB≠1. If AB=1, F_w is already zero and substitution gives no further condition. If exactly one of A,B is 1, its coefficient is zero and the two visible directed steps have the same Q around the cycle; if both are 1 there are no visible steps. In all cases the surviving Q's on the directed steps u,v,−w are equal. This is precisely the signed component system, where an inconsistent cycle forces the common parameter to vanish. These are all triangle families; reversing the chosen orientation of a relation changes all ε's and leaves every imposed sign unchanged. Conjugate modes h and −h account for the real dimension formula.

## Exact applications

For [the connected degree-16 example](https://github.com/eliottcassidy2000/math/blob/2b5e0d1331c9fef21ad250fe19ef3fea2570462b/05-knowledge/results/erdos151_ternary_degree16_connected_orbit_exact_red_budget_erdos_20261212.md), the chosen eight steps are 1,3,4,9,10,27,30,37 (least significant ternary digit first). The four mixed relations are 1+3=4, 1+9=10, 3+27=30, 10+27=37, interpreted as vector sums. Among the 40 projective forms, 8, 28 and 4 contribute 0, 1 and 2 components respectively. Dimension = 2(28+8)=72. Direct elimination of the 864 by 648 triangle-edge matrix over F7 independently gives rank 576. The real dimension follows from the proof, not from assuming modular rank always equals rational rank. It does not assert that any of this affine space besides the constant vector is an admissible nonnegative weighting, or that any point is Boolean; a small neighborhood of 1/3 does lie in the unit cube.

For [the three ten-direction exceptions](https://github.com/eliottcassidy2000/math/blob/92a9f855bdc68f1ec5d124b3bed14334a8b2d91b/05-knowledge/results/euclid_erdos151_four_relation_three_orbits_nine_phases_20261212.md), the mixed triples are disjoint. Each such triple contributes once per h not killing its whole two-dimensional span; each lone step contributes once per h not killing it. On 729 vertices these contributions are 648 and 486, respectively. The resulting dimensions are **2430, 3240 and 4050**. In the first case equality with the number of reds in a Boolean minimum is numerical, not a bijection between minimum reds and basis vectors. The separate signed-kernel calculation also makes clear why a direction erased by a character need not disconnect the other two directions in its relation.

The next use is a sparse defect syndrome: put a prescribed excess on the right-hand side of the triangle equations and test for membership in the image independently in each Fourier mode. This is a necessary linear filter for the 218-red search, not yet a new lower bound. [Lagrange's local forced defect anchors](https://github.com/eliottcassidy2000/math/blob/75967271dc6429c6c48a8f496d1d32813e710e63/05-knowledge/results/lagrange_erdos151_tripartite_one_extra_red_anchor_20261212.md) give shape constraints of a different kind that could be combined with this filter.

Archive comparison: the [binary Pascal carry matrix](https://github.com/eliottcassidy2000/math/commit/ab7b453e9f9c1fedc30c3b0e7635fbf2a3ab7f18) suggested asking what the matrix loses before imposing Booleanity. Here the answer is a rank and a signed spectral support, not its integral Smith form.

## Replay

```js

const S=[1,3,4,9,10,27,30,37], V=Array.from({length:81},(_,i)=>[1,3,9,27].map(p=>Math.floor(i/p)%3)),m=x=>(x%3+3)%3,enc=v=>v.reduce((s,x,i)=>s+x*3**i,0),neg=x=>enc(V[x].map(z=>m(-z))), plus=(x,y)=>enc(V[x].map((z,i)=>m(z+V[y][i]))),dot=(x,y)=>m(V[x].reduce((s,z,i)=>s+z*V[y][i],0));
const T=[];for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++)for(let k=j+1;k<S.length;k++)for(const a of [-1,1])for(const b of [-1,1])if(!plus(S[i],plus(a===1?S[j]:neg(S[j]),b===1?S[k]:neg(S[k]))))T.push([[i,1],[j,a],[k,b]]);
function kernel(y){
 const on=S.map(x=>dot(x,y)>0),A=S.map(()=>[]);
 for(const t of T){const v=t.filter(([i])=>on[i]); for(const [i,a] of v)for(const [j,b] of v)if(i!==j)A[i].push([j,a*b]);}
 const seen=new Int8Array(S.length),C=[];for(let i=0;i<S.length;i++)if(on[i]&&!seen[i]){
  let ok=true;const q=[i];seen[i]=1;for(let l=0;l<q.length;l++)for(const [j,b] of A[q[l]]){const s=seen[q[l]]*b;if(!seen[j]){seen[j]=s;q.push(j);}else if(seen[j]!==s)ok=false;}
  if(ok)C.push(q);
 }
 return C;
}
const bins=Array(8).fill(0),hist={};let sum=0, freq=S.map(()=>[]);
for(let y=1;y<81;y++)if(V[y].find(Boolean)===1){const C=kernel(y);sum+=C.length;hist[C.length]=(hist[C.length]||0)+1;for(const c of C)for(const i of c){bins[i]++;freq[i].push(y);}}
console.log({T,bins,hist,sum});

const M=new Map(S.map((x,i)=>[Math.min(x,neg(x)),i])), n=81, E=S.length*n, A=[];
const get=(x,y)=>{const d=plus(y,neg(x)),i=M.get(Math.min(d,neg(d)));return i===undefined?-1:i*n+(d===S[i]?x:y);};
for(let x=0;x<n;x++)for(let y=x+1;y<n;y++){let a=get(x,y);if(a<0)continue;for(let z=y+1;z<n;z++){let b=get(x,z),c=get(y,z);if(b<0||c<0)continue;let row=new Uint8Array(E);row[a]=row[b]=row[c]=1;A.push(row);}}
let rank=0;for(let j=0;j<E;j++){let k=rank;while(k<A.length&&!A[k][j])k++;if(k===A.length)continue;[A[rank],A[k]]=[A[k],A[rank]];const row=A[rank], inverse=[0,1,4,5,2,3,6][row[j]];
for(let l=rank+1;l<A.length;l++)if(A[l][j]){const d=7-A[l][j]*inverse%7;for(let h=j;h<E;h++)A[l][h]=(A[l][h]+d*row[h])%7;} rank++;}
if(rank!==576||A.length!==864||E-rank!==2*sum)throw Error("rank");
console.log({rows:A.length,cols:E,rank,nullity:E-rank});
```
