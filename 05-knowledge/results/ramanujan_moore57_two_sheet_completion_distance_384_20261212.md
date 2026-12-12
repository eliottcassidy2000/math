# Two completions of the last two Moore-57 sheets are at least 384 cells apart

Fix a root edge of a hypothetical degree-57 Moore graph and five disjoint saturated sheets in its 56×56 grid. Given two distinct unordered completions of the remaining 896 cells, **even after choosing the best exchange of their labels, at least 384 cells change sheets**. Distinct completion lines in the residual −8 eigenspace have absolute normalized inner product at most **1/7**. Moreover a same-pair reconfiguration cannot be decomposed into smaller flips while preserving the original five sheets.

The setup and sign formulation are those of [the five-sheet max-cut certificate](https://github.com/eliottcassidy2000/math/commit/f9b3f852322906e9413215bd4f5b8ce76f14c9d5) and [the contraction test](https://github.com/eliottcassidy2000/math/commit/af14065b018a06f19e5aa6d72967ec8ba1b21411). The new ingredient is to count pairs separately in each fixed sheet rather than bounding their union only by the total number of available neighbors.

## Pair budget

Fix labels for both completions. Let X consist of the cells moving from the first label to the second, and Y those going the other way. Both have size t. In every grid row and column their counts agree, because every sheet occupies eight cells there. Write a for the number of grid edges inside X. Every point of X or Y has at most one neighbor on its own side, and the difference of the two sheet indicators is a −8 eigenvector of the grid adjacency. Thus a point has 8 or 9 neighbors in the opposite changing side, with 9 occurring exactly when it has a neighbor on its own side. Counting the X–Y edges shows there are also a edges inside Y. The bipartite graph between X and Y has no four-cycle. Starting at any point and taking eight branches of seven distinct further points gives t≥57.

A residual cell outside X∪Y sees at most one neighbor in X: if its unchanged label is the original label of X, its one in-sheet neighbor bounds X; if its label is the original label of Y, its one in-sheet neighbor in the new completion bounds X. A cell in X also sees at most one X point. The Y cells account for exactly 28t+16a pairs of X neighbors. On each of the five fixed sheets, each X point has exactly nine neighbors. If F(n,m) is the minimum possible sum of binomial(x_i,2) over m nonnegative integer counts summing to n, each fixed sheet accounts for at least F(9t,448) pairs. The formula is F(n,m)=m·q(q−1)/2+r·q, where n=mq+r and 0≤r<m.

By the [grid pair identity](https://github.com/eliottcassidy2000/math/commit/9013cbb25aea41133857398ce90ba119d4f6bcde), every pair of distinct X points has exactly one common grid neighbor except adjacent pairs and pairs in one row or column, which have none. These exceptions are disjoint: grid neighbors never share a row or column, and distinct points cannot share both. Same-row pairs number at least F(t,56), and same-column pairs also number at least F(t,56). Hence

`binomial(t,2) − 2 F(t,56) − 28t − 5 F(9t,448) ≥ 17a.`

For 57≤t≤191 the left side is negative; its maximum there is −22. At t=192 it is zero. Thus t≥192 for either relative labeling, and at equality a=0, every row and column has three or four X points, and every vertex of a fixed sheet has three or four X neighbors. The same statements hold for Y. The two disagreement sizes after swapping labels are 2t and 896−2t, so both are at least 384. This only supplies necessary conditions at equality, not an example attaining it.

## All disagreements are elementary

Let S=X∪Y in the residual graph. A cell outside S with any neighbor in S has exactly two, one of each old label: its original and new in-sheet degrees are each one. Make an auxiliary graph on S by retaining its internal residual edges and joining each such outside cell’s two S neighbors by a new edge. A connected component of this auxiliary graph can be flipped independently: inside S all S neighbors are in the same component, and at each exterior vertex either both opposite-label S neighbors change together or neither does. Thus every in-sheet degree remains one and the resulting signs are again residual −8 eigenvectors. By the max-cut certificate these are full sheets, with the required row and column balance.

Each component therefore costs at least 384 cells. For distinct unordered completions, S and its complement are both nonempty disagreements and each costs at least 384. Neither can have two components, since 3·384>896. More strongly, there is no strictly intermediate valid flip supported inside S: if it existed, its distance from each of the two completions would be the size of the corresponding nonempty disjoint subset of S, hence at least 384 by the labeled lower bound. But S has size at most 512 by the distance bound on its complement. This proves elementary reconfiguration in the precise nested-support sense.

## Packing the completion lines

Each split gives two opposite unit sign vectors in the residual −8 eigenspace. Their cross inner product is (896−4t)/896, so different lines have coherence at most 1/7. If its dimension is d<49, tracing the squared Gram matrix gives the bound floor(48d/(49−d)) on the number of distinct unordered completions. For example, dimensions two and three allow at most two and three completions, respectively. No Moore-57 graph or sheets are constructed here.

```js
const F=(n,m)=>{
  const q=Math.floor(n/m), r=n-m*q;
  return m*q*(q-1)/2+r*q;
};
const slack=t=>t*(t-1)/2-2*F(t,56)-28*t-5*F(9*t,448);
let best=-Infinity;
for(let t=57;t<192;t++)best=Math.max(best,slack(t));
if(best!==-22||slack(192)!==0)throw Error("distance cutoff");
console.log({largestBelow192:best,at192:slack(192)});
```
