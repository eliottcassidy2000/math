# The full distance ladder of the 17-word primitive secant register

Extends [Euler's cubic bank](https://github.com/eliottcassidy2000/math/blob/321d8573baf03a0df9833c3ccc8dd78ee520c8b3/research/euler-cap6-primitive17-secant-K6-regular-bank.md) using the same marked 8+9 register, physical endpoint indices 0 through 10. The six moving endpoints are V={1,2,3,5,6,7}; the other five are fixed. Independent wrong reports and erasures require Hamming distance d=2t+s+1. This is not a claim about prime adjacency or shared endpoint corruption.

## The theorem

For distinct physical interval reads the minimum bank size at distance d is
- 3d for 1<=d<=5;
- 6d-15 for 6<=d<=10;
- impossible for d>10.

For d=1,2,3,4,5 the numbers of optimal labelled banks are respectively 2,69,70,15,1. These are all the d-regular graphs on K6 except for 13 perfect matchings at d=1 and **one** disjoint union of triangles at d=2. For d=6,...,10 the exact count is binomial(5,d-5)^6. All optimal banks contain K6 and attach each moving endpoint to an independently chosen (d-5)-subset of fixed endpoints. Thus the one-error optimum nine extends to two errors 15, three errors 27, four errors 39. For independent repeatable reads the optimum is always 3d.

## Proof

Euler's six singleton-star witnesses force degree >=d at every moving endpoint. Each edge internal to V contributes two degrees, each edge to a fixed endpoint one, others zero. This gives lower bound 3d; with at most 15 internal edges the stronger bound 6d-15. Also every vertex has just 10 incident distinct reads, proving impossibility above 10. Attainment of either lower bound forces the structures stated.

On a pair of words, let delta_i be the difference of their prefix positions. A secant separates them iff its endpoint deltas differ. Thus the equality partition of the deltas defines a complete multipartite separating graph. Among the six moving endpoints there is never a constant delta vector: finite replay below checks this exactly. Every nontrivial partition has a singleton or can be coarsened to a two/three-vertex cut. The d=3,4,5 assertions follow from the cut bound k(d-k+1) for a simple d-regular graph on each smaller side k=1,2,3. For d=1 and 2 the census below is exhaustive.

For d>=6, let k be the number of changed moving endpoints. For 1<=k<=5 the complete internal graph separates at least k(6-k) secants and the fixed attachments supply another k(d-5). The sum k(d+1-k) is at least d (concavity, endpoints k=1 and 5). For k=6 the fixed attachments supply 6(d-5), already >=d. This establishes the whole nonrepeatable frontier.

For repeatable reads write d=5q+r, 0<=r<5. If q>=1 take q copies of K6 and an arbitrary simple r-regular graph on it (exists for every r; union of r disjoint perfect matchings). A coarsened cut of size k<=3 separates at least q k(6-k)+max(0,k(r-k+1)) reports. For k=1 this is d; for k=2,3 it is >=d as well by direct subtraction. For q=0 use the optimal examples above. Hence 3d is sharp for arbitrary d, without any asymptotic bound.

## The exact two-triangle defect

At d=2, 60 labelled Hamiltonian six-cycles all work; nine of the ten complementary triangle pairs work. The unique bad pair {1,2,7}|{3,5,6} has witness words 4336324635 and 6316326435, with delta=(2,2,0,0,0,2). The complementary cubic graph is K3,3 and all nine of its edges separate this same witness. Thus a failed three-plus-three decomposition and its successful nonplanar dual use exactly the same six named marks. The minimum honest banks are {15,26,37} and {13,26,57}, with each pair written by its endpoint labels.

Three historical dictionary entries become literal here: the K3,3 versus K5 planarity transition is a *cut* criterion not a primality equivalence; the 8+9 square-sum/17 split supplies a named six-coordinate register; the 1,1,1,5 tournament-tiling and Ferrers seam work teaches retaining a marked integral lift before gluing. The distinction between cutting a triangle pair and counting all orbit pairs is the same integrality distinction in Hadamard's crown inventory: forgetting labels is not a harmless averaging operation.

## Replay (JavaScript)
```js
const W=["4336324635","4336326435","4336542435","4354324635","4354362435","4354542435","4534324635","4534362435","4534542435","6136324635","6136326435","6136362435","6136542435","6154362435","6316324635","6316326435","6316362435"];
const X=W.map(w=>{let s=0;return [0,...[...w].map(x=>s+=+x)]});
const V=[1,2,3,5,6,7], A=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)A.push([V[i],V[j]]);
const pc=x=>{let c=0;while(x){x&=x-1;c++}return c};
let P=[];
for(let i=0;i<X.length;i++)for(let j=0;j<i;j++){
 let mask=0; A.forEach(([u,v],l)=>{if(X[i][u]-X[j][u]!==X[i][v]-X[j][v])mask|=1<<l});
 if(!mask)throw Error("constant moving delta"); P.push(mask);
}
let ok=[];
for(let d=1;d<=5;d++){
 let n=0;
 for(let m=0;m<32768;m++)if(pc(m)===3*d){
  const deg=V.map(u=>A.reduce((s,e,k)=>s+Number(e.includes(u)&&Boolean(m>>k&1)),0));
  if(deg.every(x=>x===d)&&P.every(p=>pc(p&m)>=d))n++;
 }ok.push(n);
}
if(ok.join()!=="2,69,70,15,1")throw Error("distance census");
```
