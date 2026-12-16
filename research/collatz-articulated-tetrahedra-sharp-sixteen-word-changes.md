# Sixteen column changes are necessary and sufficient in the two-tetrahedron word ordering

A [literal wide merger-bank construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797416736402479) programs the edge-XOR words of two tetrahedral comparison blocks joined at one articulation. It asks whether much narrower programming can work. Here is an obstruction from the full label family, not just one triangle: **in every ordering of the 64 label assignments, some edge column changes at least 16 times**. An explicit ordering attains exactly 16. Thus 16 is the pure ordering threshold, and a necessary floor-spread budget for a literal bank. Sufficiency here is for bit columns, not for realizing them by specific multiplication-table cells or merger trajectories.

## Lower bound by total cut size

Normalize the shared vertex to bit zero, leaving three free bits in each K4. Two successive assignments differ by a nonzero change of vertex labels. The set of edge columns that change is the cut induced by those changed labels. In a nonconstant K4 the cut has size 3 or 4; the shared vertex is fixed, so every distinct assignment pair changes some block nontrivially. Each of the 63 successive pairs therefore changes at least three columns. The twelve columns together make at least 189 changes. One column must make at least ceil(189/12)=16.

In a literal bank, fix the positive product carried by a marked cell and sort the 64 table orders. Its floor quotient is monotone in the order; each change in its floor parity consumes at least one unit of total quotient spread. The floor of the product divided by the largest order must therefore be at least 16 below its floor quotient at the smallest order, for at least one of the twelve cells on that rail. The argument works on either rail whenever the same full incidence family is encoded there. It is independent of the adaptive or fixed noisy-query budgets.

## An ordering attaining the bound

In each block use the four single-vertex cut directions: flip one free bit, or flip all three (equivalent to flipping the shared vertex's bit for that block's edge signatures). Encode them as changes 1,2,4,7 in the first block and 8,16,32,56 in the second. Each edge belongs to exactly two of the four cut directions in its own block. In the 64-word walk below, seven directions occur eight times and one occurs seven times. Hence each edge column changes 15 or 16 times. The walk is a Hamilton path in the Cartesian product of two copies of K4,4: each four-direction block graph is complete bipartite according to bit parity.

```js
const W=[0,7,63,56,48,8,40,32,24,16,23,47,15,31,39,55,51,50,54,52,53,49,9,11,10,14,12,13,29,61,45,37,5,21,17,41,33,1,57,25,27,26,18,19,20,22,30,28,60,59,43,44,46,62,58,42,34,35,36,38,6,2,3,4];
const D=[1,2,4,7,8,16,32,56], C=Array(8).fill(0);
const edges=[];
for(const shift of [0,3])for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
 const X=[0,1,2,4].map(k=>k<<shift);edges.push(X[i]^X[j]);
}
const parity=x=>{let b=0;for(;x;x&=x-1)b^=1;return b};
let T=Array(12).fill(0);
if(W.length!==64||new Set(W).size!==64||W.some(x=>x<0||x>=64))throw Error("words");
for(let i=1;i<W.length;i++){
 const z=W[i]^W[i-1],j=D.indexOf(z);if(j<0)throw Error("cut");
 C[j]++;for(let k=0;k<T.length;k++)T[k]+=parity(z&edges[k]);
}
if(Math.max(...T)!==16||T.reduce((a,b)=>a+b)!==189)throw Error("threshold");
console.log({directions:C,changes:T});
```

This is a global obstruction from the full articulated bank, rather than a single triangle. What remains is a simultaneous integer product/order realization at or near that theoretical floor spread.
