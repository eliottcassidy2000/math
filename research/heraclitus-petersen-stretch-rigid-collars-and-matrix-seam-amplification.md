# The 4/3 collar is rigid, but a binary matrix seam is not Hamming-stable

The [all-depth Petersen theorem](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/research/golden-geodesic-petersen-linear-stretch-all-depths.md) is relative to the shortest lift of the **same marked word**, 3^r |x|. It is not a multiplier paid at each depth. The [perfect-matching formulation](https://github.com/eliottcassidy2000/abstract-structures/blob/d959a3bc65b9678ebd0d0a4ecfdaf8cb87339626/research/petersen-perfect-matching-collar-matrix-stretch.md) gives an exact defect formula. These are for the 75-edge register and its iterates, not for readout on the paper’s spherical mesh.

## The finite collar constraint that persists forever

In the one-persistent-port schedule, each original cubic vertex chooses one of three excluded-port patterns to charge at each depth; the other live modes take their shortest linear lift. Let C_i(x) be the number of charges met by x at round i. The exact weight is 3^r|x|+2 Σ_i 3^(r−i) C_i(x). If x already attains 4/3 at round one, **it may not be charged again at any positive subsequent depth**: any later positive summand would exceed the bound, with no cancellation possible.

For a representative first-round optimal Petersen list
```
[0,0,1,0,2,2,0,1,1,0]
```
the tight words are the five eight-cycles with lexicographic edge masks 1902, 20851, 23784, 26307, 27702. At each old vertex their active inputs show exactly two excluded ports, so the third port is forced in the transported two-bit state at every later round. The resulting list is
```
[1,2,0,1,0,1,2,2,0,1].
```
This holds for each of the 24 optimal first lists by relabeling, and is entirely checked by the finite census below. Thus **any locally propagated optimal schedule through any r≥2 has exactly one possible continuation of its charges**, once the first rank-two charge list is fixed. This uniqueness is about the marked charges, not arbitrary nonlocal linear sections or choices at dormant ports.

For a perfect matching M in a general cubic graph the two phases give C₁=|x∩M|, C₂=|x|−2|x∩M|, and weight 4·3^(r−1)|x|−C₂. Consequently this particular section has worst stretch
```
4/3 − 3^(−r) min over simple cycles C of (1−2|C∩M|/|C|).
```
Indeed every nonzero even word in a cubic graph is a disjoint union of simple cycles, and its normalized defect is a weighted average of their defects. The bound is tight at finite depth for this section exactly when M has an alternating cycle, equivalently when the graph has another perfect matching. The equality criterion is a statement about the matching section, not a lower bound for all cubic graphs. On Petersen the worst words are the same five tight cycles at every depth.

## A stronger matrix bridge: exact quadratic cost for all 3-edge-connected cubic graphs

[Ramanujan](https://github.com/eliottcassidy2000/math/blob/0e4b527503456064516f7082cd86408425943ef1/research/ramanujan-petersen-shortest-lifts-nine-quadratic-collar-channels.md) proves the nine-channel result on Petersen. The cut criterion in that work gives a general exact extension: **every 3-edge-connected cubic graph on n vertices needs and suffices with n−1 one-layer ANDs of linear forms to implement shortest lifts**, at any positive depth, with linear pre- and postprocessing over F₂.

Write the three bits at v as (a,b,a+b). The local short-arc decision has quadratic part q_v=ab. Its polarization equals the inner product of the three marked bridge inputs of two cycle words. A sum over a vertex subset S therefore gives the inner product restricted to the cut δ(S). Summing over all vertices yields zero, since each edge is read twice.

For any nonempty proper S, contract each connected component of G[S] and G[V∖S], leaving a bipartite multigraph Q on the crossing edges. Every cut of Q is an original cut, so Q is 3-edge-connected. Choose any edge e of Q. Removing it still leaves two edge-disjoint paths between its ends, by the edge cut/path theorem. Appending e to each path produces two cycles whose intersection is exactly e; their inner product is one. Each lifts to an even word on G with the same marked crossing pattern: inside each contracted component, pair the incident odd endpoints and join each pair by a path. Hence the polarized sum for S is nonzero. The all-vertex relation is the only one.

A single AND supplies at most one independent polarization, giving the lower bound n−1. For attainment compute any n−1 of the q_v and recover the last from their sum plus the linear correction. Shortest lifts at deeper rounds need only the original two named local bits per original collar, so each output bit remains a function of two bits vanishing at zero and is linear in a,b,ab; no new ANDs are required. Conversely a shortest deep output projects to a shortest first-round output. The 3-edge-connectivity assumption concerns the actual wired cut, not merely local valence.

A degree-two Moore graph is an odd cycle; each even local port space there is rank one, so no product is needed and the shortest linear collar triples exactly. The Petersen graph, the degree-three diameter-two Moore graph, has nine channels. The same n−1 law on K₃,₃ and the cube illustrates that this is **not a Moore bound or a degree-57 nonexistence argument**.

## What square matrix products do when the middle port is forgotten

In the [two-tiling matrix chart](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/research/lagrange_tournament_tiling_alignment_tensor_polytope_20261212.md), outside the original graph, let X,Y be two marked n×n tournament adjacency matrices and P swap just two middle labels i,j. Then
```
XPY−XY = −(X[:,i]−X[:,j]) · (Y[i,:]−Y[j,:]).
```
It has rank at most one over any field. But the **exact maximum Hamming support is (n−1)²**, over F₂ or the integers. In each difference vector the entries at coordinates i,j have exactly one nonzero, by the zero diagonal and the complementary opposite arcs. Every other coordinate can be made nonzero independently, in each of the two matrices. Thus a one-swap error in the middle label can affect a whole marked square minus a row and column, despite changing only one rank channel. For unrestricted binary matrices the maximum is n² instead.

Adding any number of *matched* outer linear collars A,B maps u vᵀ to (Au)(vᵀB), so the one-swap defect remains rank one (or vanishes) at every depth. Invertible collars keep it nonzero; they need not preserve Hamming weight. This separates the two diagnostics: the Petersen bound keeps a named rank-two port with a single persistent charge and controls actual write support; the matrix identity keeps an exact rank-one seam defect but cannot promise a 4/3 Hamming bound after throwing the alignment away. This is distinct from the [older neutral metagraph collars](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/05-knowledge/results/metagraph_order22_height23_19_81_20261202/README.md), which fix two tiling bundle counts while multiplying Hamiltonian height.

## Exact replay

```js
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const V=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)V.push((1<<a)|(1<<b));
const E=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(V[i]&V[j]))E.push([i,j]);
const I=V.map((_,i)=>E.flatMap((e,j)=>e.includes(i)?[j]:[]));
const words=[];
for(let x=1;x<1<<15;x++){
 const t=I.map(L=>L.reduce((s,e,i)=>s|((x>>e&1)<<i),0));
 if(!t.some(z=>wt(z)%2))words.push({n:wt(x),x,t:t.map(z=>z?Math.log2(7^z):-1)});
}
const score=(t,a)=>t.reduce((s,p,i)=>s+(p===a[i]),0);
const ways=[];
for(let i=0;i<3**10;i++){let q=i,a=V.map(()=>{let k=q%3;q=(q-k)/3;return k;});if(words.every(({n,t})=>2*score(t,a)<=n))ways.push(a);}
if(ways.length!==24)throw Error("first phase");
for(const a of ways){
 const tight=words.filter(({n,t})=>2*score(t,a)===n);
 if(tight.length!==5||tight.some(x=>x.n!==8)||tight.reduce((s,q)=>s^q.x,0))throw Error("tight cycles");
 const allowed=V.map((_,i)=>[0,1,2].filter(p=>tight.every(x=>x.t[i]!==p)));
 if(allowed.some(x=>x.length!==1))throw Error("rigidity");
 const b=allowed.map(x=>x[0]);
 if(words.some(({n,t})=>2*score(t,a)+score(t,b)!==n))throw Error("matching");
}
const tests=[[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]]];
tests.push(Array.from({length:9},(_,i)=>[i%3,3+Math.floor(i/3)]));
tests.push(Array.from({length:8},(_,x)=>[1,2,4].filter(b=>x<(x^b)).map(b=>[x,x^b])).flat(),E);
for(const T of tests){
 const v=1+Math.max(...T.flat()),L=Array.from({length:v},(_,i)=>T.flatMap((e,j)=>e.includes(i)?[j]:[]));
 const add=(x,A)=>{while(x){let i=31-Math.clz32(x);if(A[i])x^=A[i];else{A[i]=x;return true}}return false};
 const B=[],m=[];
 for(let x=1;x<1<<T.length;x++)if(L.every(Y=>Y.reduce((s,j)=>s^(x>>j&1),0)===0)&&add(x,m))B.push(x);
 const Q=[];
 for(const [a,b] of L){let y=0,k=0;for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++)y|=(((B[i]>>a&1)&(B[j]>>b&1))^((B[i]>>b&1)&(B[j]>>a&1)))<<k++;add(y,Q);}
 if(Q.filter(Boolean).length!==v-1)throw Error("polarization");
}
console.log("24 rigid schedules; quadratic ranks 3,5,7,9");
```
