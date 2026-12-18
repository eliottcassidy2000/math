# Exact two-shift repair of a quadratic endpoint clock, and a Hall obstruction

**PROVED for the local affine endpoint model, not actual prime tapes.** In the [sparse repair obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/65ee0109682dc3deb9bc19a770654f5a9f3707ee/abstract-concepts/gilbreath-splitting-prime-sparse-block-repair-obstruction.md), isolated replacements cost up to four adjusted block sums per period of a splitting prime. Keeping the same shift across consecutive free endpoints gives the exact optimum: either zero or **two** per period. In contrast, across several primes even arbitrarily many block alterations may not suffice if the offset alphabet is fixed.

## The one-prime switch law

Let F(i)=ai²+bi+c modulo an odd p, with a nonzero, and use the integer offsets 0 and 2 at every nominal endpoint. Require that the repaired endpoint be nonzero modulo p. Walk along consecutive integer endpoints and count alterations of block sums, which are exactly changes of offset from one endpoint to the next.

Let R0 be the nominal roots F(i)=0 (forcing offset 2), and R2 the shifted roots F(i)=−2 (forcing offset 0). The sets are disjoint. At any other endpoint either offset is legal. In a finite interval, list its forced endpoint labels in order; if the first or last offset is prescribed, insert it in that list (assuming it is legal). The least number of altered blocks is precisely the number of successive differing labels on that list. Each transition requires one switch, and carrying the last forced label until the next force of the other label achieves equality.

On the cyclic period the cost is 0 if either root set is empty. Otherwise each set is either the center point or a reflected pair around the same center −b/(2a). In centered residues, write any nontrivial pair as ±r with 1<=r<=(p−1)/2. Two disjoint pairs therefore have nested extreme positions in the centered linear order, and exactly two changes in cyclic order. A central singleton gives the same two changes. No alternation with four changes can occur. Thus the finite-interval optimum is 2L/p+O(1) for L blocks if both root sets are nonempty, or O(1) if one is empty, even with legal pinned endpoint shifts. The result makes no primality assertion. With p>=11 and all B_i>=20, the cited seven-interior-position argument fills each resulting block with eight positive even gaps and no local divisibility. No depth-six saturation is inherited.

For fixed a,b and varying constant term, the number of constants making both root sets have two distinct roots is exactly
`
 (p−3−chi(d)−chi(−d))/4,  d=2/a.
`
After completing the square this counts x and x−d simultaneously nonzero squares. Use the indicator (1+chi(x)−1_(x=0))/2 and the correlation sum chi(x)chi(x−d)=−1. The latter follows by completing the square and counting solutions to u²−v²=d²: there are p−1 from the nonzero choice of u−v. Repeated-root cases are excluded from this count but included in the switch law.

## Several primes: exact obstruction to a fixed alphabet

Fix a finite set P of distinct odd primes, and a finite offset alphabet E whose residues are pairwise distinct at every prime of P. Put an edge between offset e and prime p iff F(i)+e has some root modulo p. There is an index modulo prod_(p in P) p at which **every** offset fails iff this bipartite graph has a matching covering E.

Necessity: at the given index, choose one obstructing prime for each offset. A prime cannot obstruct two different offsets, by distinct residues. Sufficiency: choose a root for each matched pair; CRT imposes them on the same index. If there is no covering matching, at every index at least one offset is legal for the full finite bank (the statement itself does not optimize switches). Thus with just shifts 0 and 2, if one prime splits F and another splits F+2, every interval containing a full product period for those two primes has an unrepairable endpoint. This holds even if *every* block sum could be altered. Conversely the one-prime sparse-repair phenomenon by itself says nothing about that palette-wide obstruction.

This extends the [exact affine endpoint address](https://github.com/eliottcassidy2000/math/blob/ec13a9afde23dd1966fe1c357059c5ebd0720cbd/research/fermat-gilbreath-affine-prime-endpoints-splitting-clock.md) to a sharply specified bounded cumulative-error model. Any application to actual primes still requires controlling the actual cumulative error alphabet and finding the relevant prime bank below the endpoints. The matching criterion also explains why adding more offsets, as in the original finite-bank repair, changes the answer.

## Replay

Translation removes b from the one-prime period. The check covers 3,128 leading/constant pairs across seven primes, then all 143 choices of the constant modulo 11·13 for the two-prime test.

```js
let cases=0, banks=0;
for(let p of [11,13,17,19,23,29,31])for(let a=1;a<p;a++){
 const mod=x=>(x%p+p)%p, d=mod(2*Array.from({length:p},(_,i)=>i).find(i=>a*i%p===1)), chi=x=>{x=mod(x);if(!x)return 0;for(let i=1;i<p;i++)if(i*i%p===x)return 1;return -1;};
 let both=0;
 for(let c=0;c<p;c++){
  let label=[];for(let i=0;i<p;i++){let y=mod(a*i*i+c);if(y===0)label.push(1);if(y===p-2)label.push(0);}
  let count=0;for(let i=0;i<label.length;i++)count+=+(label[i]!==label[(i+1)%label.length]);const need=(label.includes(0)&&label.includes(1))?2:0;
  if(count!==need)throw Error([p,a,c]);both+=+(chi(-c*d*Array.from({length:p},(_,i)=>i).find(i=>2*i%p===1))===1 && chi(-(c+2)*d*Array.from({length:p},(_,i)=>i).find(i=>2*i%p===1))===1);
  cases++;
 }
 if(both!==(p-3-chi(d)-chi(-d))/4)throw Error([p,a,both]);
}
for(let c=0;c<143;c++){let f=i=>i*i+c;let roots=(d,p)=>Array.from({length:p},(_,i)=>i).some(i=>(f(i)+d)%p===0);
 let predicted=(roots(0,11)&&roots(2,13))||(roots(2,11)&&roots(0,13));
 let dead=Array.from({length:143},(_,i)=>i).some(i=>[0,2].every(d=>[11,13].some(p=>(f(i)+d)%p===0)));
 if(predicted!==dead)throw Error(c);banks++;}
console.log({cases,banks});
```
