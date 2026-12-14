# All three height-five starting triples have infinite unanchored bridges

Use the [forced gcd toll chart](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md), the [inverse rib](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/gilbreath-zero-sibling-inverse-rib.md), and the [square-offset ramp for height three](https://github.com/eliottcassidy2000/math/blob/c7f94757721ca6c9eab182649994db79dc93187d/research/weil_gilbreath_admissible_persistent_low_orange_square_tail_20261214.md).

A height-five origin that could reach an orange cell at the prime-3 wall must begin by paying 1 twice. The possible seed triples, up to reflection, are (5,1,2), (4,5,1), (6,5,1). The resulting height three must bridge a span of zero siblings before it pays the last one at the wall's forced parity row. Here we isolate the off-wall zero phase: each of those initial triples has an infinite continuation passing every prime wheel.

| Half-gap tape | All cumulative prime offsets |
|---|---|
| (5,1,2,3,4,5,…) | {0} ∪ {10+j(j+1): j≥0} |
| (1,5,4,5,6,7,…) | {0,2} ∪ {(j+3)(j+4): j≥0} |
| (1,5,6,7,8,9,…) | {0,2} ∪ {12+j²+11j: j≥0} |

In every tape row one is (4,1,1,…), hence row two is (3,0,0,…), which is fixed by adjacent absolute differences on the half-line. The first two charges are both one: start at 5, choose its neighboring one, and choose the adjoining width-two sibling with height one at step two. Continue extending to the right after that. Thus there is no gap-independent upper bound on this phase from admissibility alone, even if the exact first oriented triple is fixed.

For an odd prime p any monic quadratic has exactly (p+1)/2 values, by completing the square. Adding at most two exceptional entries leaves at least one class whenever p≥7. At p=2 all offsets are even. At p=3 the three occupied sets in table order are {0,1}, {0,2}, {0,2}; at p=5 they are {0,1,2}, {0,1,2}, {0,2,3,4}. These omissions may depend on p, as in ordinary prime-tuple admissibility. No one shift is asserted to give infinitely many primes, and no shift is required to anchor the fixed prime-3 wall. In particular these are obstructions to a *local* wheel argument, not counterexamples to Gilbreath.

In the real consecutive-prime prefix below 20 million, the longest initial matches to these three prescribed ramps contain respectively 8, 7 and 5 gaps. The first longest matches start at 128,971, 1,375,727 and 3,086,009. They give actual straight zero-charge bridges of 5, 4 and 2 steps after the first two charges. The finite checks only concern these three specific ramps, not all height-five routes.

```js
console.log((() => {
const N=20_000_000,a=new Uint8Array(N+1);
for(let p=2;p*p<=N;p++)if(!a[p])for(let j=p*p;j<=N;j+=p)a[j]=1;
const p=[];for(let i=3;i<=N;i+=2)if(!a[i])p.push(i);
const make=(h,last)=>[...h,...Array.from({length:20},(_,j)=>last+j)];
return [make([5,1,2],3),make([1,5,4],5),make([1,5,6],7)].map(b=>{
let best=0, starts={},counts={};
for(let i=0;i<p.length-1;i++){
let j=0;while(j<b.length&&p[i+j+1]-p[i+j]===2*b[j])j++;
if(j>=3){for(let k=3;k<=j;k++){counts[k]=(counts[k]||0)+1;if(!(k in starts))starts[k]=p[i];}best=Math.max(j,best);}
}
return {best,starts,counts};
});
})());
```
