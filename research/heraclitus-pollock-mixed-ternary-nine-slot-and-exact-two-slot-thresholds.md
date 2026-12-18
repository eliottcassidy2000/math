# One thinned index bank for all five Pollock shapes: nine ternary slots and exact low-level two-slot thresholds

Combine [the one-family ternary arity bounds](https://github.com/eliottcassidy2000/math/blob/93f40af7d4254aa612009be99ebdbc2c356f601f/research/pollock-sharp-density-and-slot-budgets-for-thinned-ternary-banks.md) with [the mixed-family periodic divisibility gate](https://github.com/eliottcassidy2000/math/blob/53303ee2da198a1d399007d7b97f924c4eaf95ff/research/pollock-mixed-family-periodic-avoidance-universal-index-gate.md). A periodic bank admits one index n at a time; any of the five shapes may be used there. The claim below is about a bounded number of distinct physical indices and congruences, not eventual integer completeness with unrestrictedly many slots.

**Uniform ternary bound.** Density strictly above 1/9 suffices to cover every class modulo every power of 3 with exactly nine distinct indices. The density endpoint 1/9 really can fail even with unrestrictedly many slots. For two slots the sharp worst-case density thresholds at moduli 3,9,27 are respectively 1/9, 5/27 and 20/81 (strict inequalities). The last threshold is attained by one specific index bank modulo 81 which misses both 9 and 18.

## Why nine suffice

Let B be the union of the five available output supports modulo Q=3^k. If H stabilizes 9B and is proper, project onto the cyclic quotient of size d=[G:H]. Since the octahedral polynomial O(n)=(2n³+n)/3 distributes uniformly on every ternary modulus (each input branch n mod 3 separately distributes uniformly), the projected support has more than d/9 labels. For d≥9 it therefore contains at least d/9+1 labels. For d=3 it contains at least two: as n runs modulo 9, the five outputs are all equal only at n=0 or 1, each in exactly one index class and with different common values. If all allowed outputs were one class mod 3, the input bank would have density at most 1/9. The ternary quotient of 9B is aperiodic, so the iterated [Kneser inequality in the subset-sum method](https://arxiv.org/html/2612.28414v1#S5.SS1) forces at least 9|B mod H|−8≥d elements, contradicting a proper sumset with that stabilizer. Thus 9B is all of G. A common period of the input and all output labels supplies as many distinct physical indices as wanted for one output label, by using distinct period blocks. At the density endpoint keep only n=0 mod 9: all five outputs vanish mod 3, giving failure at any arity.

For contrast, at 2 density strictly above 1/2 suffices with two slots for every dyadic modulus, by the isometric octahedral bijection (unit derivative and identity mod 2) and the intersection of B with its reflection whenever |B|>Q/2. The common even-index bank at equality has all five values even, so the threshold for mixed dyadic banks is sharp.

## Exact small-modulus two-slot census

For a fixed target t and Q odd, a support B missing t in 2B omits the fixed point t/2 and contains at most one member of each pair {a,t−a}. Extend B to a transversal of these pairs without introducing t. The largest possible index density for such a transversal is the fraction of n mod 3Q whose **five** output labels all belong to it. All labels are periodic mod 3Q, and saturation selects exactly those admissible index classes; no arbitrary-period thinning can gain extra mass. Thus there are 2^((Q−1)/2) choices per target, not 2^(3Q) index banks. Reusing one output twice is legitimate because enough distinct indices realize it in a periodic bank.

The table gives numerators over the index period 3Q in target order:
- Q=3: 1,1,1.
- Q=9: 3,5,4,4,5,5,4,4,5.
- Q=27: 12,16,13,16,16,15,15,15,15,20,16,13,15,16,15,14,15,15,20,16,13,14,16,15,15,15,15.

At Q=27 the unique maximizing bank for each of the two maximizers is the same: the explicit residue list modulo 81, [0,1,3,10,12,19,21,28,30,37,39,46,48,55,57,64,66,73,75,79]; use that list as the certificate. The proof gives an upper arity of nine at the sharp ternary density, not its optimality there, and no positive-index bound for hitting an actual target integer.

## Exact replay

```js
const mod=(x,q)=>(x%q+q)%q;
const V=n=>[n*(n+1)*(n+2)/6,n**3,(2*n**3+n)/3,(5*n**3-5*n*n+2*n)/2,(9*n**3-9*n*n+2*n)/2];
const expected={3:[1,1,1],9:[3,5,4,4,5,5,4,4,5],27:[12,16,13,16,16,15,15,15,15,20,16,13,15,16,15,14,15,15,20,16,13,14,16,15,15,15,15]};
for(const Q of [3,9,27]){
 const masks=Array.from({length:3*Q},(_,n)=>V(n).reduce((z,v)=>z|(1<<mod(v,Q)),0));
 const outputs=[],winners=[];
 for(let t=0;t<Q;t++){
  const pairs=[];
  for(let a=0;a<Q;a++){const b=mod(t-a,Q);if(a<b)pairs.push([a,b]);}
  let best=-1;const banks=new Set();
  for(let s=0;s<2**pairs.length;s++){
   const q=pairs.reduce((u,[a,b],j)=>u|(1<<((s>>j&1)?a:b)),0);
   const good=masks.flatMap((v,i)=>(q&v)===v?[i]:[]);
   if(good.length<best)continue;
   if(good.length>best){best=good.length;banks.clear();}
   banks.add(good.join(","));
  }
  outputs.push(best);
  if(best===Math.max(...expected[Q]))winners.push([t,[...banks]]);
 }
 if(String(outputs)!==String(expected[Q]))throw [Q,outputs];
 console.log({Q,winners});
}
```
