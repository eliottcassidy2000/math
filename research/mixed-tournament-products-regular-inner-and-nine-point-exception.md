# Mixed tournament products: recursive factor recovery and the nine-point exception

The [four Paley products on two distinct primes](https://github.com/eliottcassidy2000/math/blob/0c40a710e2467affc7b2cec094c227e6b497cd7c/research/mixed-paley-two-prime-tournament-clocks-four-types.md) use a minority matching to synchronize relabelings. The same construction works with a **regular** inner tournament A on p≥3 vertices and any **doubly regular** outer tournament B on q≥3 vertices. The inner factor need not be Paley or doubly regular. Apart from p=q=3, the q blocks of size p are recoverable from the unlabelled tournament, and the automorphism group is exactly Aut(A) × Aut(B).

That makes the product iterable. Start with any regular A of odd order at least five, and append any ordered list of doubly regular outer factors, repeats allowed. Peel off the last factor using the marked block recovery and then recurse in one block. The automorphism orders multiply, rather than behaving like the iterated wreath products of lexicographic substitution. The prime-factor chain is not needed. The direct recursive decoder assumes the factor order list is given; it is not an assertion that arbitrary factor lists are uniquely recoverable.

## Proof

Write a=(p−1)/2, b=(q−1)/2=2β+1, β=(q−3)/4, C=pβ+a. Arc directions agree with A inside each outer block. Between blocks the single minority target has the same inner label and points in the B direction, while every different inner label points in the opposite direction. Every vertex has outdegree a+(p−1)b+b=(pq−1)/2, so the inner regularity needed to iterate is preserved.

For two vertices in the same block, the common out-neighbor count is (p−2)b+c_A(x,x'), where c_A counts common out-neighbors inside A. For distinct blocks it is C for matching labels, and C or C+2 for different labels. The source calculation requires only inner regularity: in the unmarked layers the singleton/singleton, complement/complement and mixed categories have sizes β,β,b; the two marked layers contribute a for equal labels or a−1/a+1 for unequal labels. These are the only places A enters.

For p≥9 the smallest within-block score exceeds C+2 by at least (p−4)β+(p−7)/2>0; the same holds for p=7, q≥7. For p=7, q=3 the strict threshold C+2 retains within-block pairs having c_A>0. Each vertex has sum of c_A over other vertices equal to a(a−1)=6, with c_A≤a−1=2, so the retained graph has minimum degree three on seven vertices and is connected. For p=5, the graph c_A=1 is a 5-cycle: the sum is exactly two at every vertex and c_A≤1. If q≥11 the strict upper threshold works directly. For q=7 it keeps c_A=1; for q=3 the score equal to 3 keeps exactly c_A=0, the complement 5-cycle. For p=3, q≥7 the within-block score is C−β, strictly below the cross-block floor. These tests recover the blocks in every claimed case. Within-block tournaments recover A; between blocks the *minority* direction recovers B, and its matching makes the inner permutations agree in every block. Conversely a common inner relabeling and any outer automorphism preserve the construction.

## Why the exception is real

On the nine points write (x,y) in F₃², with both factors oriented by +1. Set z=x+y. Whenever z changes, the arc points in the +1 direction of z regardless of how the change is divided between x and y. When z is fixed it points in the −1 direction of y. Thus the mixed tournament is actually the lexicographic product of two directed triangles in *different* blocks, namely z constant. Its automorphism group has order 3⁴=81, not 3²=9. Its original y-block partition has **nine** images under this group: its stabilizer is the synchronized product of order 9. The 27 individual images of a single old block in the exact replay are consistent with that partition orbit. Draw the boundary with z instead of y and a different block structure becomes visible.

This is a checkable instance of the marked-versus-unmarked distinction: local labels can specify an honest tensor construction without canonically surviving after all labels are forgotten. It is not a claim about all factorizations of an arbitrary tournament.

```js
const A=Array.from({length:9},(_,a)=>Array.from({length:9},(_,b)=>{
  const x=a%3,y=(a-x)/3,X=b%3,Y=(b-X)/3;
  return y===Y?(X-x+3)%3===1:x===X?(Y-y+3)%3===1:(y-Y+3)%3===1;
}));
const part=new Set(),block=new Set();let n=0;
function rec(P,U){
  const a=P.length;
  if(a===9){
    n++; block.add(P.slice(0,3).sort().join());
    part.add([0,3,6].map(i=>P.slice(i,i+3).sort().join()).sort().join(";"));return;
  }
  for(let b=0;b<9;b++)if(!(U>>b&1)&&P.every((x,i)=>A[a][i]===A[b][x]))
    rec([...P,b],U|1<<b);
}
rec([],0);
if([n,part.size,block.size].join()!=="81,9,27")throw Error("exception");
```
