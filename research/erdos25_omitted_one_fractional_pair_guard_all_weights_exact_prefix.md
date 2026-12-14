# The omitted-one fractional pair-guard bill at arbitrary weights

[Parmenides's matching reduction](https://github.com/eliottcassidy2000/abstract-structures/commit/2a4eb46fe1008d78551da781494a78a39c7d0030) and [Cauchy's odd central triangle](https://github.com/eliottcassidy2000/math/commit/3c8e6ca54a223d8fd6ce7ef49503eb84aec28c5c) price the omitted-one guard bank in a near-uniform neighborhood. Outside that neighborhood the matching need not use the entire packet. An exact reduction to *partial* fractional matchings gives the answer everywhere.

Sort the n>=3 positive weights as w_1<=...<=w_n. Buy nonnegative fractions of pairs at prices w_i w_j, so every (n-1)-set contains at least one unit of total purchase. For t>=3 let M_t be the minimum fractional perfect-matching bill on the t lightest vertices. Then the exact guard price is

    min_(3<=t<=n) 2 M_t / (t-2).

Thus for an optimal t, discard the other n-t weights, reverse-pair the kept ranks, replace an odd median fixed point by the central triangle at half strength, then multiply the bank by 2/(t-2). With total packet mass at most one, allowing shorter nontrivial singleton guards does not lower the bill: replace their mass by the same amount on each pair extension at no higher cost.

## Projectivize the guard constraints

For a guard bank x put X=sum_(i<j) x_ij. The omitted-i constraints are exactly deg_x(i)<=X-1. Feasibility implies X>=n/(n-2)>1 by summing them. Thus f=x/(X-1) satisfies deg_f(i)<=1, and if H=sum f then H=X/(X-1)>1. Conversely every fractional matching f with H>1 produces a feasible purchase x=f/(H-1). Its bill is C(f)/(H-1), where C(f)=sum w_iw_j f_ij.

Take any convex decomposition of f into extreme fractional matchings. If L is the least ratio at an extreme with H>1, then C-L(H-1)>=0 at every extreme: it follows from the definition when H>1 and from C>=0 otherwise. It holds throughout by affinity. Thus some minimizing extreme suffices. No nonnegativity restriction on dual omitted-row prices needs to be dropped.

For clarity, the extremes of the fractional matching polytope are disjoint unit edges and half-weight odd cycles, plus isolated vertices. To see necessity, remove unit edges and argue in a remaining positive component. If its edge count exceeds the number of tight vertex constraints, a nonzero kernel direction permits a small two-sided perturbation. A tree component with fractional edges has at least two slack leaves, so fails this count. A component with a cycle must have equal numbers of vertices and edges and all vertices tight; it cannot have any leaf, so is a cycle. Even cycles admit alternating perturbations and odd ones force halves. The converse follows directly from the tight degree equations and fixed zero edges. This is the familiar [half-integral matching structure](https://www.sciencedirect.com/science/article/pii/S0024379513006204) applied after identifying the saturated support.

An extreme with t used vertices has H=t/2. Their matching bill is minimized on the t lightest weights: relabel used vertices in order onto that prefix, so no purchase becomes more expensive. Conversely a minimum fractional perfect matching on the prefix, scaled by 2/(t-2), is feasible even when the omitted vertex is outside the prefix. This proves the formula. For distinct weights no heavier vertex can replace a lighter one in an optimal extreme, since every used vertex contributes a positive edge price.

## Explicit sorted formula and all optimal banks for distinct weights

For even t the reverse rank assignment is a derangement and attains the ordinary rearrangement bound. For odd t=2m+1 the doubled matching cost is the cost of a zero-diagonal doubly stochastic assignment: symmetrize any minimizing derangement to obtain the converse. There is a useful direct proof of the central correction. Put d_i=w_(i+1)-w_i and let N(i,j) count assignment arrows from ranks >i to ranks >j. Expanding products w_u w_v expresses the objective as an assignment-independent part plus sum d_i d_j N(i,j). Each N(i,j)>=max(t-i-j,0). The forbidden median diagonal implies N(m,m+1)+N(m+1,m)>=1: otherwise the last m rows fill the first m columns and leave the median row only its own column. The reverse pairing outside the median triple and either cyclic orientation on that triple attain all other lower bounds and exactly one of these cross counts. Thus the guard price can be written as

    min_(3<=t<=n) [
       sum_(i=1)^t w_i w_(t+1-i)
       + 1_(t odd) (w_(m+1)-w_m)(w_(m+2)-w_(m+1))
    ] / (t-2),

where m=(t-1)/2 in the odd case. This gives the exact extra cost of forbidding the median diagonal, even away from uniform weights. The reverse sums are coefficients of the single square (sum_i w_i z^(i-1))^2.

For distinct weights every d_i is positive. Equality forces all threshold counts to their displayed values, except for which of the two median cross counts is one. Taking differences of the threshold counts uniquely recovers the assignment matrix; symmetrizing the two odd orientations gives the same median-triangle matching. Thus for distinct weights the optimum guard banks form the convex hull of the scaled canonical banks for the minimizing prefix lengths. Indeed any extreme not attaining the optimum has strictly positive C-L(H-1), and the change of normalization only reweights the mixture by H-1.

Every prefix size can genuinely win: set its t weights equal to one and make the remaining weights sufficiently large. Within the light block the candidate price t/(t-2) decreases strictly with t, and any longer candidate uses an expensive vertex with degree one. Small distinct perturbations retain the preference. For example w=(1,1,1,100,100) buys only the first triangle at unit weights, costing 3; insisting on a full-packet perfect fractional matching would give 401/3.

**Scope:** this prices a finite omitted-one certificate. It does not prove a universal cap for arbitrary packet sizes or solve Erdős #25.

## Replay

The replay enumerates every subset and all derangements on that subset, without using the median formula to score them, and checks the explicit prefix bill. 
```js
function formula(w){
 w=w.slice().sort((a,b)=>a-b);
 let best=[Infinity,1,0];for(let t=3;t<=w.length;t++){
  let S=0;for(let i=0;i<t;i++)S+=w[i]*w[t-1-i];
  if(t&1){let m=t>>1;S+=(w[m]-w[m-1])*(w[m+1]-w[m]);}
  if(S*best[1]<best[0]*(t-2))best=[S,t-2,t];
 }return best;
}
function brute(w){
 let best=[Infinity,1];let n=w.length;
 for(let bits=0;bits<(1<<n);bits++){
  let I=Array.from({length:n},(_,i)=>i).filter(i=>(bits>>i)&1);
  let d=I.length-2;if(d<1)continue;
  function go(j,free,S){
   if(j===I.length){if(S*best[1]<best[0]*d)best=[S,d];return}
   for(let i of free)if(i!==I[j])go(j+1,free.filter(x=>x!==i),S+w[i]*w[I[j]]);
  }
  go(0,I,0);
 }return best;
}
let seed=1729,checked=0;function random(m){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%m}
for(let n=3;n<=8;n++)for(let j=0;j<40;j++){
 let w=Array.from({length:n},()=>1+random(30));
 let [a,b]=formula(w),[c,d]=brute(w);if(a*d!==b*c)throw Error([w,a,b,c,d]);checked++;
}
let examples=[];for(let t=3;t<=7;t++){let a=Array.from({length:8},(_,i)=>i<t?1:100);let b=formula(a);examples.push(b);if(b[2]!==t)throw Error(b);}
console.log({checked,examples});
```
