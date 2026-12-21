# Two-silent-lie anchored pair banks: sharp infinite 7-block family
The [three-row h=8 fixed-distance census](https://github.com/eliottcassidy2000/math/blob/87a95f5f9b56dc385792c36fedf926c17f33560d/research/hardy-gilbreath-three-row-fixed-distance-ladder-through-eight.md) and [our double-triangle classification](https://github.com/eliottcassidy2000/math/blob/6439b3023a64a68ccb5a2d25cdcdab3fb0bdfebf/research/shannon-gilbreath-shallow-mixed-fault-double-triangle-classification.md) suggest a separate bound for two lies (distance five). Allow arbitrary named singleton or pair checks, represented as a multigraph on h even phases plus the distinguished root. Every nonempty even phase subset must have cut size >=5. Arbitrary pairs are a relaxation of physical Pascal rows 0,1,2.

**Theorem.** For h>=6 even, the number of reports is at least ceil((12(h+1)-1)/7). Moreover for h=7t−1, t odd positive, the exact optimum in the arbitrary pair model is **12t+1**. In particular no 15-read bank can use only singleton and pair checks at h=8. At h=32 the lower bound is 57. The unrestricted Pascal model may use higher-weight masks and be more efficient.

## Degree bound
Let n=h+1. Root degree is >=5 from the all-phase difference. If any phase has degree <=1, all other phases have degree >=4, giving total degree >=4h+2 (degree zero gives an even stronger 5h). This exceeds the claimed bound for h>=6. In the remaining case at most one phase has degree two, since two would violate the even pair cut. Write t0=0 or 1 for its presence. All remaining vertices have degree three or >=4, with L of degree three and X=n-L-t0 of degree >=4 (root included). Degree-three phase vertices are independent, since their pair cut with an edge is <=4; they cannot be adjacent to the degree-two exception. Hence the high degree sum is >=max(3L+2t0,4X+1). The +1 is the extra root degree. Sum all degrees, minimize the maximum of the two affine lower bounds in L, obtaining
- t0=0: E >= (12n+3)/7.
- t0=1: E >= (12n−1)/7.
Rounding gives the stated lower bound.

When n=7t and E=12t, t0=1 is forced, and the two bounds imply L=4t−1, X=3t. All high degrees are four except the root of degree five, and their sum is exactly two more than total low degrees. Thus there is exactly one high-high edge. The exceptional degree-two phase must have both edges to the root: adjacency to any degree-four phase would make the pair cut <=4. The remaining three root incidences cannot all be high-high edges, so some degree-three phase v is joined to the root. But the complement of {root,exception,v} is a nonempty even phase set with cut size at most 5+2+3−2(2+1)=4, a contradiction. Thus E>=12t+1.

## Sharp construction with arbitrary pair locations
Make t identical blocks, each with three high vertices H_0,H_1,H_2 and four low vertices L_0,...,L_3. Start with K_{3,4} inside each block, remove the three diagonal edges H_i L_i (i=0,1,2), replacing them by H_i in that block to L_i in the next block cyclically. For t=1 this simply gives K_{3,4}. The graph has 7t vertices, high degree four, low degree three, 12t edges. Designate one high vertex as root and add one edge from it to any low vertex. Total 12t+1.

Before the added edge every cut of size <=4 isolates a single vertex on one side:
- A block is partial when its chosen subset is nonempty and not the whole block. Internal cut of every partial block is >=2. Three or more partial blocks force >=6.
- With no partial blocks, any nontrivial cyclic change in constant block memberships has at least two transitions, each costing three edges.
- With two partial blocks and total cost <=4, both internal cuts must equal two. In a block K_{3,4} minus the three-edge matching the only internal cut-two subsets are a singleton L_i, i=0,1,2, or its complement. This follows by checking the 126 proper subsets (or directly from degree/split counts). Their outgoing high membership triple is constant while their incoming L_0,L_1,L_2 triple is nonconstant. Every predecessor has constant high triple, so at least one external edge crosses, contradiction.
- With exactly one partial block, a change between consecutive whole blocks contributes three in addition to the internal >=2. If all whole blocks are constant, complement so that they are all outside. A subset within the partial block with size 1..7 has minimal total cut, including the external edges, (3,5,6,6,7,7,6), by the explicit 127-subset replay below. Thus cost <=4 only isolates one vertex. For t=1 use K_{3,4} directly: a subset of a high vertices and b low vertices has cut 4a+3b−2ab, and checking 0<=a<=3,0<=b<=4 gives the same singleton-only assertion.

Adding a root edge makes its singleton cut five. All other singleton cuts or their complements are irrelevant to nonempty even phase subsets excluding root, since h is even. Thus all relevant cuts have size at least five and the lower bound is attained. This is a *7-vertex K3,4 transport block* for the two-lie problem, distinct from the three-vertex doubled triangle block for mixed faults. It explicitly glues through three seam edges while preserving the fault distance, just as marked tournament interfaces retain continuation state. The construction uses arbitrary pair locations; we do not claim it fits span-two Pascal rows at every t.

## Finite checks
```js
const edges=[];for(let i=0;i<3;i++)for(let j=0;j<4;j++)if(i!==j)edges.push([i,j+3]);
const pc=x=>x.toString(2).replace(/0/g,"").length,mins=Array(8).fill(100),lowCuts=[];
for(let s=1;s<128;s++){let c=edges.reduce((z,[i,j])=>z+((s>>i&1)^(s>>j&1)),0);
 if(s<127&&c<=2)lowCuts.push(s);mins[pc(s)]=Math.min(mins[pc(s)],c+pc(s&63));}
if(mins.slice(1).join()!=="3,5,6,6,7,7,6"||lowCuts.join()!=="8,16,32,95,111,119")throw Error("block check");
const bank=[[0,0],[0,1],[0,3],[0,4],[0,6],[1,1],[1,2],[1,4],[1,5],[1,6],[1,7],[2,0],[2,2],[2,3],[2,5],[2,7]];
let min=16;for(let x=1;x<256;x++)if(pc(x)%2===0)min=Math.min(min,bank.reduce((s,[d,i])=>s+((x>>i&1)^(d?x>>((i+d)%8)&1:0)),0));if(min!==5)throw Error("16 point physical check");
```
This independently gives a 16-report physical h=8 witness, but the infinite theorem concerns the relaxed arbitrary pair menu. Faults are reports, not corrupted prime inputs.
