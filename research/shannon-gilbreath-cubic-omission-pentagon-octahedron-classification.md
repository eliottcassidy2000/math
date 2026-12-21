# The cubic extremal omission tables are a pentagon and an oriented octahedron

A pure k-site omission height table h is 0 or 1 on every proper subset of [k] and has h([k])=H≥2. [Hardy's Boolean degree bound](https://github.com/eliottcassidy2000/math/blob/672599b02180998e94ea820ae641cfb8144dea20/research/hardy-gilbreath-three-omissions-delayed-and-zero-cubic.md) gives degree≥ceil(k/2). [Riemann's four-site quadratic classification](https://github.com/eliottcassidy2000/math/blob/5b3d9e1334936fe0abd7121b4b5ecdcc30bc8970/research/riemann-gilbreath-four-omission-quadratic-table-classification.md) includes the tetrahedral graph. At the next two sizes, the extremal height tables of degree three have exact geometric classifications.

## The five-site maximum is 5, attained by the twelve labelled pentagons

Average h over permutations to obtain a univariate cubic p(t) in Hamming weight t. For 0≤t<5, p(t)∈[0,1]. Lagrange interpolation at t=0,1,3,4 gives
```
p(5)=−(2/3)p(0)+(5/3)p(1)−(10/3)p(3)+(10/3)p(4) ≤5.
```
Equality forces h=0 on layers0,3 and h=1 on layers1,4 (averages 0 and1 of binary tables force every member).

Write e_ij=h({i,j})∈{0,1}. The quadratic coefficient is e_ij−2; the cubic coefficient at a triple is 3−Σ_pair⊂triple e_pair. On a four-set U, evaluating the cubic polynomial gives h(U)=4−Σ_pair⊂U e_pair. It must be 1, so every induced four-vertex subgraph of the graph e has exactly three edges. Summing over vertex deletions gives five edges; each vertex then has degree two. On five vertices this is **exactly C5**. Conversely every C5 gives the required proper layer values and full height5. The exact labelled count is 5!/10=12. No computation is needed for the extremal classification.

## The six-site maximum is 4, attained by the thirty labelled oriented octahedra

Now average a six-site cubic and interpolate at t=0,1,4,5:
```
p(6)=−p(0)/2+p(1)−5p(4)/2+3p(5) ≤4.
```
At equality layers0,4 are all zero and layers1,5 all one. Write e and t for the binary pair and triple evaluations. The pair coefficient is e−2 and the triple coefficient is t+3−sum of its pair evaluations. For A a four-set, let E_A,T_A be the sum of its e and t values. Evaluating gives E_A−T_A=4. For each five-set B, evaluating gives 2E_B−T_B=14. Sum the four-set equations inside B: 3E_B−2T_B=20. Solve: E_B=8,T_B=2. Each pair belongs to four five-sets, each triple to three, so globally E=12 and T=4. Every vertex has e-degree4, so the three missing edges form a perfect matching. The graph e is the octahedron's 1-skeleton.

For a four-set containing two complete matched pairs, E_A=4 and T_A=0. Thus none of the marked triples contains an antipodal matched pair: they are triangular octahedral faces. For a four-set containing exactly one complete matched pair, E_A=5 and T_A=1. Its two transversal faces differ by flipping just that pair; exactly one is marked. The eight transversal faces are the vertices of a cube, and the marked four must be one of its two parity classes, i.e. **one of the two tetrahedra inside the cube dual to the octahedron**. Conversely each antipodal matching and either cube parity class gives the desired layers and full height 36+T−3E=4. Count: 15 perfect matchings ×2 parity classes=30. The two extremal constructions are genuine tournament-style relational dictionaries rather than a coincidence of numbers: the five-site extremum gives a cycle, and the six-site extremum gives a matching, an octahedron, and a tetrahedral orientation.

## Exhaustive cubic census by gluing faces rather than scanning all truth tables

The full abstract degree-three counts, grouped by full height, are:
```json
{"five":{"2":187820,"3":36560,"4":2210,"5":12},"six":{"2":1690360,"3":38220,"4":30}}
```
These counts include all labelled tables satisfying the pure failure conditions. For a function multiaffine in an extra flag, h(x,y)=f(x)+y(g(x)−f(x)). Degree≤3 iff both faces have degree≤3 and their cubic coefficient vectors match. Thus enumerate the Boolean and punctured four-dimensional faces, then glue by their common cubic signatures. Record the new cubic coefficients involving y as the differences of quadratic coefficients. Aggregate the five-dimensional face families by their new signatures and glue once more. The counts are exact integers (not a sampling argument), and neither classification asserts realizability by actual prime deletions.

Three older structural transfers: [Mac Lane/Ferrers phase split and tournament cube](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/tournament_cube_zeckendorf_ferrers_packing_20261209.md) keeps a common marked face rather than independent local summaries; [Reed–Muller tiling cube](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/reed-muller-on-the-tiling-cube.md) gives the exact face-difference degree criterion; [Petersen dodecahedral lift](https://github.com/eliottcassidy2000/math/commit/12990671b75180477e70756b43697d6f270bbebd) retains the orientation bit of a geometric lift. The six-site matching/cube parity is the actual combinatorial orientation here.

## Replay
```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n},N=16;
const B=new Map(),G=new Map(),quad=Array.from({length:N},(_,i)=>i).filter(i=>pop(i)===2),cubic=Array.from({length:N},(_,i)=>i).filter(i=>pop(i)===3);
function moeb(v){let a=v.slice();for(let j=0;j<4;j++)for(let i=0;i<16;i++)if(i>>j&1)a[i]-=a[i^(1<<j)];return a}
function reg(M,a,bits,H){let sig=cubic.map(i=>a[i]).join(","),q=quad.map(i=>a[i]);let list=M.get(sig);if(!list)M.set(sig,list=[]);list.push({q,bits,H});}
for(let bits=0;bits<1<<16;bits++){let a=moeb(Array.from({length:16},(_,i)=>bits>>i&1));if(a[15]===0)reg(B,a,bits,1);}
for(let bits=0;bits<1<<15;bits++){let a=moeb(Array.from({length:16},(_,i)=>bits>>i&1));let H=-a[15];if(H>=2){a[15]=0;reg(G,a,bits,H);}}
let b5=new Map,g5=new Map,counts5={};
for(let [sig,L] of B){let M=G.get(sig)||[];
for(let x of L){
 for(let y of L){let key=sig+";"+y.q.map((v,i)=>v-x.q[i]).join(",");b5.set(key,(b5.get(key)||0)+1);}
 for(let y of M){let key=sig+";"+y.q.map((v,i)=>v-x.q[i]).join(",");let t=g5.get(key);if(!t)g5.set(key,t=new Map());t.set(y.H,(t.get(y.H)||0)+1);counts5[y.H]=(counts5[y.H]||0)+1;}
}}
let counts6={};for(let [sig,g] of g5){let b=b5.get(sig);if(!b)continue;for(let [H,a] of g)counts6[H]=(counts6[H]||0)+a*b;}
if(JSON.stringify(counts5)!=='{"2":187820,"3":36560,"4":2210,"5":12}'||JSON.stringify(counts6)!=='{"2":1690360,"3":38220,"4":30}')throw Error("census");
```

The next prime-specific target is whether any of these minimal-degree tables occurs in the pure five- or six-omission census. The maximum theorem itself is abstract, not a consecutive-prime counterexample.
