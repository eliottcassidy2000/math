# A loss-spectrum test for forcing many loose edges in physical scalar Catalan charts

[Hadamard's connected tree](https://github.com/eliottcassidy2000/math/commit/8732e8090a42b236a432add3f457e4952c6d0ee3) forces logarithmically many loose edges using a chosen cost function. [Erdős's thick bipartite realization](https://github.com/eliottcassidy2000/math/commit/4ed017a7c06d7feb13524d86ed8b39b2925edccb) allows arbitrary scalar columns with the actual local Catalan loss. The following test depends only on the local table, not on replacing it by the synthetic one. It does not show the actual table passes the test along an unbounded prime sequence.

Let Q=p be prime, and ell:F_p->[0,infinity) be the local cost with ell(0)=0 and delta=min_(b!=0) ell(b)>0. For h ports let N_h count ordered vectors b in F_p^h with sum ell(b_i)<=h delta. If **N_h-1<p**, there is a scalar decoder with h nonzero coefficients and a nonzero target for which the unique optimum uses every port, with normalized loss h. In the thick realization this means every optimum has exactly h loose bridges, while mere feasibility would allow any one bridge.

## Cheap vectors as forbidden hyperplanes

Fix one cheapest nonzero label b_*. For coefficients c=(c_i) prescribe target W=b_* sum c_i. A different affordable vector b hits W exactly when
```
sum_i c_i (b_i-b_*) = 0  (mod p).
```
Each is a proper hyperplane. Uniform independent c_i give probability 1/p for it, so fewer than p forbidden vectors cannot cover the coefficient space. The vector with one b_i set to zero is affordable, thus a surviving c has every coefficient nonzero. The all-zero competitor shows W!=0. The constant vector with every b_i=b_* costs h delta and is the only affordable solution. For the actual table, take the thick realization with cuts more expensive than the all-tight-block benchmark; its proof ensures optima cannot evade the scalar decoder by breaking a block.

The same argument is deterministic via conditional expectation: on fixing successive c_i, every equation with a future nonzero coefficient still has conditional probability 1/p. A now-closed equation contributes 0 or 1. Choose a coordinate that does not increase the total expected number of hits; the final integer is below one. This uses the explicit finite affordable set and makes no runtime claim when that set is large.

## A scalar analytic certificate and two obstructions

For t>0 put Z(t)=sum_b exp(-t ell(b)/delta), including the b=0 term. Then N_h <= [exp(t) Z(t)]^h. In particular if these normalized partition functions are bounded at one fixed t along a prime family, there are physical marked charts with support proportional to log p along that family. A sufficient example condition is a uniform radial lower bound ell(b)/delta>=c min(b',p-b') in some unit coordinate b', for c>0. It bounds Z(t) by 1+2/(exp(tc)-1). This is a **condition to check**, not a description of the actual Catalan table.

Conversely let B be the set of cheapest nonzero labels, b=|B|. In *any* scalar bank over F_p, with at least ceil((p-1)/b) nonzero ports, those ports already suffice for every target at cost ceil((p-1)/b) delta. Apply [Cauchy-Davenport](https://www.cambridge.org/core/journals/combinatorics-probability-and-computing/article/abs/combinatorial-nullstellensatz/E32C7ED059D6B92C6C67E18CC716872A) repeatedly to sets c_i({0} union B), each of size b+1. Therefore every cheapest certificate has support at most ceil((p-1)/b) (if there are fewer nonzero ports, use the port count instead). One arbitrary nonzero port also yields the upper bound floor(max ell/delta). A wide cheap tier or a short loss range can rule out large optimal support even though the columns are completely programmable. For nonuniform allowed budgets the same sumset argument works whenever the sum of the counts of nonzero affordable labels (labels of cost at most the chosen port budget) is at least p-1; the sum of the corresponding budgets bounds the resulting cost.

This leaves a concrete distinction from the composite private-coordinate example: at prime modulus large optimal support is a statement about **low-loss spectrum**, not about which multiplication maps are surjective. The finite integer-loss method in [the bounded-defect chart study](https://github.com/eliottcassidy2000/math/commit/3f44b4a046d294eaa3b9e8aa87576b8bf4508fe6) is one way to check the spectrum at a specified modulus and page cap. Neither this conditional family nor the synthetic examples settle unrestricted #600.

## Replay for a symmetric test table

For the synthetic cyclic distance ell(b)=min(b,p-b), delta=1 and the partition-function estimate permits any h with (3+2 sqrt(2))^h<p. Direct exact hyperplane avoidance gives these examples: p=17,h=2; p=67,h=3; p=331,h=4, with 13,63,321 affordable vectors respectively. They verify the construction, not the actual physical prices.
```js
function make(p,h){
 const B=[];function go(x,b){if(x.length===h){if(!x.every(z=>z===1))B.push(x.map(z=>z-1));return}
  for(let z=-b;z<=b;z++)go([...x,z],b-Math.abs(z));}go([],h);
 if(B.length>=p)throw Error('union bound unavailable');
 let D=[];
 for(let pos=0;pos<h;pos++){
  const hits=Array(p).fill(0);
  for(let row of B){if(row.slice(pos+1).some(Boolean))continue;
   const v=row.slice(0,pos).reduce((s,x,i)=>s+x*D[i],0);
   for(let x=0;x<p;x++)if((v+row[pos]*x)%p===0)hits[x]++;
  }
  D.push(hits.indexOf(Math.min(...hits)));
 }
 const W=D.reduce((x,y)=>x+y,0)%p;
 if(!W||B.some(row=>row.reduce((s,x,i)=>s+x*D[i],0)%p===0))throw Error([p,h,D]);
 return {p,h,W,D,candidates:B.length+1};
}
console.log([make(7,1),make(17,2),make(67,3),make(331,4)]);
```
