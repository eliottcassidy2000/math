# Frozen prime ports: private exits and a conditional prime-label compiler

The atlas's [square-sum endpoint register](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/square-sum-endpoints), [three factor windows](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gauss-three-factor-windows-ordered-square-bicliques.md), and [the first-25 arithmetic atlas](../05-knowledge/results/first25_prime_pi_840_clock_20261204/README.md) separate actual sums from ordinal labels. The [Ogg hostile control](../05-knowledge/results/session32_square_monster_20261023/PRIME_BLOCK_CARDINALITY_HOSTILE.md) is exactly why shared/exclusive contacts should be read on the original labels.

## Exact frozen bank

These first exits were independently obtained by [Hadamard](https://github.com/eliottcassidy2000/math/commit/75d27e7c1cb263075b5a9a81ebb856c9289bb436); we retain them here as a check, not a new census. The new transfer below moves the whole bipartite labeling while preserving exact incidence and order.

The only isolated ports in the bank of primes ≤97 are 37,43,67. Their first exit primes in the same order are 107,101,257. Their first **private** exit primes are instead 863,101,257, at square roots 30,12,18. The sole prime beyond the bank that ever contacts one of these three and another frozen port is 107, which touches both 37 and 89.

This is not a bounded scan assumption about late shared contacts. For distinct frozen ports p,q and outside m that touches both, the sorted roots v>u satisfy (v−u)(v+u)=|p−q|. Enumerate the positive divisor pairs a<b of that explicit difference with equal parity, put v=(a+b)/2, and read m=v²−max(p,q). This is a complete finite list over any fixed finite bank. In particular, m≤(|p−q|+1)²/4−max(p,q), though the divisor test is sharper. After passing this finite register, *every* outside square contact, prime or not, is private to its chosen frozen port.

For two odd prime labels the square is divisible by four, so the labels lie in opposite mod-four classes. The exceptional prime 2 can be assigned the 1-class: all of its neighbors are 7 mod 8. Thus the physical prime square-sum graph is bipartite. An ordinal graph with an odd cycle cannot be faithfully realized by actual prime labels; cardinality-preserving relabeling is not enough.

## Conditional lift, globally moving ports

Assume [Schinzel's Hypothesis H](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/58DA5908C4350207695CD4FE83396F53/S0008439500006470a.pdf/on_sierpinskis_conjecture_concerning_the_euler_totient_div.pdf), the simultaneous prime-values conjecture for primitive irreducible positive-leading polynomials whose product has no fixed prime divisor. Every finite induced bipartite square-sum graph with distinct positive integer labels admits arbitrarily large prime-label realizations of exactly the same graph and the same rank order. Keep the chosen bipartition A,B. Replace each label x by (4x+2)t²+1 on A and (4x−2)t²−1 on B, then take t=2u.

All the new polynomials in u are primitive, have positive leading coefficient, and evaluate to ±1 at zero. The plus polynomial has no rational root. The negative polynomial has leading coefficient 4(4x−2), nonsquare because 4x−2 has odd 2-adic valuation. Thus all are irreducible and no fixed prime divides their product. On opposite shores the sum is exactly 4t²(x+y), preserving edge and nonedge and preserving any distinctions among edge-square labels. On a single shore the primes have equal residues modulo four, so no edge appears. Distinct original labels maintain their ordering for all sufficiently large t (the leading coefficients may tie if opposite shores had labels at distance one). To avoid that tie while preserving original sums, first multiply every original label by 4, a square scaling. Then the leading coefficient order is strict, as required.

The frozen and moving constructions are not interchangeable: two distinct frozen ports have only finitely many common contacts by the divisor identity. A *single* frozen odd port p has infinitely many private prime exits conditional on H applied to 4u²−p: it is irreducible and contains no fixed prime divisor (only p could divide its value at zero, and it fails at one). None of this claims unconditional infinitely many prime exits.

### Relay consequence

Combine the lift with [Hadamard's three-edge integer relay](https://github.com/eliottcassidy2000/math/commit/91f3822f0a3562f2aec359e05434d1bc6428d019). First subdivide every edge of an arbitrary finite graph once, creating a bipartite graph. Place its finitely many vertices at independent integer labels (an interval short enough that all sums lie between consecutive squares suffices). Apply the relay to each edge. Replacing an edge by an odd three-edge path preserves bipartiteness. The result is an induced integer square-sum labeling of the graph with every original edge replaced by a six-edge path. Hypothesis H therefore gives arbitrarily large all-prime labels realizing that exact induced subdivision, not necessarily the original graph or original labels.

## Exact replay

```js
const prime=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true};
const sq=x=>Number.isInteger(Math.sqrt(x));
const bank=Array.from({length:98},(_,i)=>i).filter(prime);
const ports=bank.filter(p=>bank.every(q=>p===q||!sq(p+q)));
if(ports.join()!=="37,43,67") throw Error("ports");
let shared=[];
for(const p of ports)for(const q of bank)if(p!==q){
 const d=Math.abs(p-q);
 for(let a=1;a*a<d;a++)if(d%a===0){
  const b=d/a;
  if((a+b)%2===0){
   const m=((a+b)/2)**2-Math.max(p,q);
   if(m>97&&prime(m))shared.push([p,q,m]);
  }
 }
}
if(JSON.stringify(shared)!=="[[37,89,107]]")throw Error("shared");
const exits=ports.map(p=>{
 let first=null, privateExit=null;
 for(let r=Math.ceil(Math.sqrt(98+p));privateExit===null;r++){
  const m=r*r-p; if(!prime(m))continue;
  first??=m;
  if(bank.filter(q=>sq(m+q)).length===1)privateExit=m;
 }
 return [p,first,privateExit];
});
if(JSON.stringify(exits)!=="[[37,107,863],[43,101,101],[67,257,257]]")throw Error("exits");
console.log(exits);
```
