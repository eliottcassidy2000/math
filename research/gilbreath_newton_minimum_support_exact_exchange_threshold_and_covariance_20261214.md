# Newton minimum-support repairs: exact edit connectivity and covariance

The [weighted Newton subword circuit](https://github.com/eliottcassidy2000/math/blob/94265ddfeb5a9fd8a3f2848f91bdd1f9b977f5d9/research/ramanujan_gilbreath_weighted_newton_minimum_subword_circuit.md) counts or samples minimum supports. It also answers a different question: how many labels must change together to navigate between those repairs without increasing their weight?

Take period P=2^s and nonzero Newton order r<P. Minimum supports have size W=2^(s−popcount(r)), and let Q=2^v₂(r). Connect two distinct minimum supports if they differ by removing and replacing at most k labels. **The exact connectivity threshold is W/Q**. Thus one-label exchange works exactly at r=P−2^t (plus the trivial single support at order zero). In those cases the supports are partition matroid bases, one selected address per lane. Every other order fails the matroid basis-exchange axiom.

## Exact obstruction, including restricted supports

View the subword polynomial as a full binary tree of gates: a product takes both children, a sum takes exactly one. From the root down, the operation levels are the bits of r from low to high (preceding the gates at leaves), with a product at zero and sum at one. At any node, the number of selected leaves in each feasible term is fixed; call it its support size. At a sum node all leaves of its two branches are disjoint. To change branch requires replacing exactly that node's full support size, regardless of surrounding choices. A sequence of smaller moves cannot get around this: at the first change either that node switches directly or a selected sum ancestor switches, which needs at least as many replacements.

Conversely one can transform inside product children separately, and at a sum either stay in one child or change branches in a single move that replaces the entire support there. This gives a complete recursion for the components: product combines child components; a sum with support size ≤k joins its nonempty branches, and one with larger support size leaves its branches separate. In the unrestricted tree the largest sum-node support is at the first sum level, after log₂ Q product levels, so it is W/Q. With forbidden leaves (e.g. deleting from a specified reference word) prune infeasible branches first: the threshold is the largest support size of a reachable sum with two feasible branches; if none, there is one support. Pins can also be treated by deleting branches that cannot contain the required kept leaves, while preserving the homogeneous support size.

For r=P−2^t all product levels lie above all sum levels, giving the independent lanes. If another order had matroid bases, basis exchange would connect the support graph by one-label moves, contradicting the threshold. For example order 10 at period 16 needs two labels changed together, whereas order 12 needs only one.

## Exact dependence under weighted support sampling

Give each site a strictly positive weight and sample minimum supports with probability proportional to the product of their site weights. Let L be the lowest common ancestor of distinct leaves u,v, and let p be its probability of being activated. Within a reached product node its child selections are independent; within a reached sum it picks one child. Thus:
- If L is a sum, u and v cannot both appear; their covariance is −Pr(u)Pr(v).
- If L is a product, they are independent conditional on activation of L. Write a,b for their conditional inclusion probabilities. Their covariance is p(1−p)ab.

In particular positive association occurs exactly when the leaves split at a product below a sum on their common route. This gives the same partition-matroid orders as the sharp boundary for nonpositive pair covariance at arbitrary positive weights. It is a law for the synthetic support distribution, not for prime-index words.

Archive transfers: [neutral tournament exchange paths](https://github.com/eliottcassidy2000/abstract-structures/commit/4ba9a2b19f9e741d7bf2c383262f15a342d8f99b) suggest pricing connectivity inside a common score fiber; [paired exchange and marked metagraph](https://github.com/eliottcassidy2000/abstract-structures/commit/37e8ac881a6c96e96cc2484b77a7872d4ced9a9e) distinguish switching whole branches from changing a representative; [inverse totient support exchange](https://github.com/eliottcassidy2000/abstract-structures/commit/99e03325e3dda1c3106cdb43323c96acf0d1bc58) motivates testing whether a feasible support family actually has basis exchange.

## Exact replay on periods through 16

```js
function pc(x){let z=0;while(x){z++;x&=x-1;}return z;}
let tested=0;
for(let P of [2,4,8,16])for(let r=0;r<P;r++){
 const want=1<<(Math.log2(P)-pc(r)),S=[];
 for(let x=1;x<(1<<P);x++)if(pc(x)===want){
   let first=P-1;while(first>=0&&!(pc(x&tab(P,first))%2))first--;
   if(first===r)S.push(x);
 }
 const v=r?want/(r&(-r)):0;
 for(let t of new Set([Math.max(0,v-1),v])){
  const reached=new Set([S[0]]),stack=[S[0]];
  while(stack.length){const x=stack.pop();for(let y of S)if(!reached.has(y)&&pc(x^y)<=2*t){reached.add(y);stack.push(y);}}
  if((reached.size===S.length)!==(t>=v))throw Error([P,r,t,S.length]);tested++;
 }
}
function tab(P,r){let z=0;for(let i=0;i<P;i++)if((i&r)===i)z|=1<<i;return z;}
console.log({tested});
```
