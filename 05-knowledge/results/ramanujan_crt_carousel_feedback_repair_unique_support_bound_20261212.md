# Carousel CRT boards have unique optimal feedback-axis repairs

December 12, 2026. In the finite CRT translation problem of [Fermat's binary-dependency chart](https://github.com/eliottcassidy2000/math/blob/9f99b02b9498051c47f10eeaf8f42e7037ad74dd/05-knowledge/results/fermat_crt_binary_dependency_fourier_rank_and_feedback_repair_20261212.md), a nonrectangular shift bank cannot beat feedback axes if **every vertex outside a directed cycle has an outgoing arc to that cycle**. Equivalently, the chart's surviving Fourier support family is closed upward, apart from the constant. This gives an exact formula and uniqueness for carousel tournaments, and is a different sufficient condition from [recursive gluing by cycles of blocks](https://app.slack.com/archives/C0CR5PHT4LR/p1797100540000879).

Let the pairwise coprime radices be m_i>1 with total volume M. All present contact coefficients are units in their target moduli. If A is the maximum product of the radices in an acyclic induced vertex set, the minimum repair size is
```text
M/A.
```
Moreover every optimal nonnegative integer shift multiset is one translate of the uniform bank on the complementary axes of the unique maximizing set.

## Product support lemma for a numerical repair array

On a product of finite coordinate sets, decompose a real function W into its interacting pieces W_S, with mean zero in each coordinate of S and constant off S. This is the tensor of the constant and zero-mean decompositions; for a CRT array it is exactly the Fourier decomposition by active coordinate set. Suppose W is nonzero. Choose an inclusion-maximal S with W_S nonzero. An alternating two-level contrast on the named coordinates S detects it: these contrasts span the tensor of zero-mean spaces, so at least one has nonzero pairing with W_S.

Apply that contrast to the actual function, fixing arbitrary coordinate values off S. Every piece not containing S cancels; all strict supersets of S are absent by maximality. The result is the same nonzero number at every outside assignment. At least one cell in the contrast must therefore have nonzero W for *each* outside assignment. In particular
```text
|support W| ≥ product_(i outside S) m_i.
```
The empty support piece uses the evaluation of the constant function and gives the same conclusion. This argument applies even if the chart has forbidden tests that do not come from a graph.

## Application and equality

For a repairing bank W, each surviving nonempty Fourier block vanishes. Fermat's support test says a nonempty S survives exactly when every vertex has an outgoing neighbor in S. Such an S contains a cycle. Conversely, the stated cycle condition makes every S containing a cycle survive, because all its other vertices have an outgoing contact to that cycle. Necessity of the condition follows by adding an external vertex with no outgoing edge to some cycle. Thus under the hypothesis the only permitted interacting pieces of W are on acyclic sets.

The product support lemma gives |support W|≥M/A, and nonnegative integer weights make total multiplicity at least support size. Fixing a maximum-product acyclic set and varying all other axes uniformly attains the bound: its nonconstant Fourier support stays inside the acyclic set. Distinct subsets cannot have the same radix product when the radices are pairwise coprime. So if a bank attains M/A then every inclusion-maximal nonzero interaction must be on the **same** maximizing set. All interactions are contained there; W depends only on that set. Its total multiplicity can equal M/A only when W is 1 at one assignment there and 0 at all others. This proves uniqueness up to translating the fixed coordinates, not just optimality of one rectangular construction.

## Odd carousel specialization

In a tournament the cycle condition is equivalent to every in-neighborhood being transitive: if a directed cycle lies entirely in the in-neighborhood of a vertex, that vertex has no outgoing contact to it; if no such cycle exists the condition holds. In the carousel on 2h+1 indices the h predecessors of a vertex induce a transitive interval. Any acyclic subset is itself transitive and has a source; it sits in the window consisting of its source and the next h indices. Conversely every such full window is transitive. The sharp repair cost is therefore total volume divided by the **largest length-(h+1) cyclic window product**.

For the order-five carousel with radices (2,3,5,7,11), the window products are 30,105,385,154,66. The unique maximizing window is (5,7,11). Exactly six shifts are necessary and sufficient, varying the 2 and 3 axes and fixing the other three. The unit-coefficient fixture has convolution rank 1,725 and 518 holes before repair; all 2,310 output addresses pass the six-shift replay. The number of holes is not needed to choose or prove the bank.

This is an exact result for the specified finite binary contact chart. Graphs admitting a cycle and a vertex with no outgoing contact to it are not covered by the equality claim.

## Replay

```js

const m=[2,3,5,7,11], d=m.length, M=m.reduce((a,b)=>a*b,1), layers=[];
const arc=(i,j)=>(j-i+d)%d>0&&(j-i+d)%d<=2;
const grid=Array.from({length:M},(_,v)=>m.map(k=>{let r=v%k;v=(v-r)/k;return r;}));
const ix=x=>x.reduceRight((s,a,i)=>a+s*m[i],0);
const Z=Array.from({length:1<<d},(_,u)=>Array.from({length:d},(_,i)=>i).filter(i=>u>>i&1));
const cycle=S=>{let stack=[];function visit(v){
  if(stack.includes(v))return true;stack.push(v);
  for(let u of S)if(arc(v,u)&&visit(u))return true;stack.pop();return false;
 }return S.some(v=>visit(v));};
let best=0,win=0,rank=1;
for(let u=1;u<1<<d;u++){
 const S=Z[u], viable=S.every(i=>S.some(j=>arc(i,j)));
 if(viable!==cycle(S))throw Error("support");
 if(viable)rank+=S.reduce((s,i)=>s*(m[i]-1),1);
 else {const t=S.reduce((s,i)=>s*m[i],1);if(t>best)best=t,win=u;}
}
if(best!==385||win!==28)throw Error("best wing");
const H=new Int32Array(M),mod=(v,q)=>(v%q+q)%q;
for(const x of grid)H[ix(x.map((v,i)=>mod(v+x.reduce((s,a,j)=>s+(arc(j,i)?a:0),0),m[i])))]++;
const R=grid.filter(x=>x.slice(2).every(v=>v===0));
if(R.length!==6||grid.some(y=>R.reduce((s,z)=>s+H[ix(y.map((v,i)=>mod(v-z[i],m[i])))],0)!==6))throw Error("repair");
console.log({rank,largestWindow:best,shifts:R.length,holes:H.filter(x=>!x).length});
```
