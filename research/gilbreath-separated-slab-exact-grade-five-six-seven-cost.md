# Minimum flip costs 16, 20 and 24 at separated-slab grades five through seven

The [minimum-support transfer](https://github.com/eliottcassidy2000/math/blob/4dfb0df76068e04d23e608d23eff8892480f4012/research/gilbreath-separated-slab-prouhet-minimum-support.md) turns a least-support order-r integer stencil into a feasible separated-slab grade-(r+1) target of exact joint cost twice the size of the stencil, with both one-slab targets feasible but increasingly expensive. Here are small explicit certificates for the next two orders.

* Order four: the sets {1,2,9,10} and {0,4,7,11} agree through cubes. Their fourth-power difference is 1,440, giving a grade-four coefficient of 60. The corresponding grade-five target 60D costs **16** flips.
* Order five: reflect the list −9,−5,−1,7,8 around zero. The first and third powers both sum to zero on the displayed list, and even powers agree with its reflection. The fifth sums differ by 25,200, so the first nonzero binomial moment is 210. Shift by nine to put all ten slots in [0,18]. The joint cost for the resulting grade-six target 210D is **20**.
* Order six: use signed pairs ±1,±11,±12 on one side and ±4,±9,±13 on the other. All odd sums vanish, and the common second and fourth sums are 532 and 70,756. The sixth sums differ by 1,209,600, making the first nonzero binomial moment 1,680. Shift by thirteen to put all twelve entries in [0,26]. The joint cost for the grade-seven target 1680D is **24**.

In each case the two sets are disjoint and individually have distinct entries. Minimality of the stencil follows from Newton's identities: fewer than r entries on either side would be determined as a multiset by the lower power sums. Thus these are optimal joint flip counts in the separation regime of the linked theorem, not claims of arbitrary target feasibility. The reflection and signed-pair constructions furnish deterministic polynomial certificates without using a table of known solutions.

```js
for(const [r,A,B,c] of [
 [4,[1,2,9,10],[0,4,7,11],60n],
 [5,[0,4,8,16,17],[1,2,10,14,18],210n],
 [6,[1,2,12,14,24,25],[0,4,9,17,22,26],1680n]
]){
 if(new Set([...A,...B]).size!==2*r)throw Error("reuse");
 let f=1n;
 for(let j=0;j<=r;j++){
  if(j)f*=BigInt(j);
  const sum=Q=>Q.reduce((s,x)=>s+BigInt(x)**BigInt(j),0n);
  if(sum(B)-sum(A)!==(j<r?0n:f*c))throw Error("moment");
 }
}
```
