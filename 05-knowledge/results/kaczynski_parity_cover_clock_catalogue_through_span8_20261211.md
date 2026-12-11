# Exact resonance-clock catalogues for repeated finite-span parity banks

2026-12-11. Euler reduced a below-distance word in a repeated span-(m+1) XOR bank to a boundary determinant of degree at most m (after erasing the row positions that fire anywhere). The determinant has Δ(1)≠0. The resulting finite resonance catalogue can be computed exactly, and its clocks are all realizable in this same physical probe model, not just in an unconstrained matrix pencil.

| span m+1 | maximal clocks under divisibility |
|---:|:---|
| 3 | 3 |
| 4 | 3, 7 |
| 5 | 6, 7, 15 |
| 6 | 6, 15, 21, 31 |
| 7 | 12, 14, 15, 31, 63 |
| 8 | 12, 42, 63, 93, 105, 127 |

A bad word on a k-fold cover (weight less than the original base distance d) must have period in units of base periods dividing both k and a listed clock. If gcd(k,p)=1 for every listed p, there is no distance loss. More generally, if the k-cover is still injective, a loss is impossible once

    k > (d−1) max_(catalogue p) gcd(k,p).

The rank-loss assertion is exact over all span-constrained banks: each displayed clock can occur with a kernel word of precisely that period on the cover, with an injective base. This does not claim every possible clock must appear in any particular bank.

## Degree budget and sharp realization

A nonconstant irreducible factor of Δ other than z has odd root order n>1, with minimum possible degree f=ord_n(2). The order of that factor to multiplicity e is n·2^ceil(log₂ e): in characteristic two the extra power raises each simple factor's multiplicity by a power of two. For disjoint factors, take the lcm of their clocks, charging e f against the degree budget. The factor z is irrelevant because the shift on a finite cycle is invertible, and z+1 is excluded by Δ(1)≠0. Repetitions of the same root order need not be considered separately: the largest multiplicity used for that order already generates its entire clock, at no greater cost.

Conversely for each such clock choose one irreducible for every selected odd root order, raise it to the specified power, and take their product P. Its constant is nonzero and P(1)=1. Put the same XOR mask corresponding to P at each site of a base period n₀ coprime to the specified clock, taking n₀ large enough for the physical span. The cyclic convolution map on the base is invertible since P is coprime to z^n₀−1. On a cover of length divisible by the clock, the recurrence P has a state of exact period equal to that clock: the companion module F₂[z]/P is cyclic and the class of 1 has no smaller period under multiplication by z. Reading this sequence cyclically yields the desired kernel word; measured in base periods its period is unchanged because n₀ was coprime to the clock.

For a general below-distance word, its repeated boundary sequence returns after at most gcd(k,p) blocks for one of the catalogue clocks. Uniqueness of interior completion for the erased bank forces the entire word to repeat along those blocks. If the original k-cover is injective, this short word fires at least one original read, making the total weight at least k/gcd(k,p). This yields the displayed finite-distance rule. In general the clock is at most 2^m−1: each primary factor's order is at most 2^(e f)−1, and their lcm is at most their product, which is less than 2^m. The table resolves the much smaller gcd-dependent bound for most k.

## Catalogue replay

```js
const ord=(u,n)=>{let y=u%n,f=1;while(y!==1){y=y*u%n;f++;}return f;};
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
const expect={2:[3],3:[3,7],4:[6,7,15],5:[6,15,21,31],
 6:[12,14,15,31,63],7:[12,42,63,93,105,127]};
for(let m=2;m<=7;m++){
 let orders=new Set;
 for(let f=2;f<=m;f++){
  const z=(1<<f)-1;for(let n=3;n<=z;n+=2)if(z%n===0)orders.add(n);
 }
 let states=Array.from({length:m+1},()=>new Set);states[0].add(1);
 for(const n of orders){
  const f=ord(2,n),next=states.map(s=>new Set(s));
  for(let j=0;j<=m;j++)for(const p of states[j])for(let e=1;j+e*f<=m;e++)
   next[j+e*f].add(lcm(p,n*2**Math.ceil(Math.log2(e))));
  states=next;
 }
 const all=[...new Set(states.flatMap(s=>[...s]))];
 const max=all.filter(x=>!all.some(y=>y!==x&&y%x===0)).sort((a,b)=>a-b);
 if(JSON.stringify(max)!==JSON.stringify(expect[m]))throw Error("catalogue "+m);
}
```

In particular order 105 at span eight is genuine (a degree-four primitive factor and a degree-three primitive factor together), unlike the span-four case in which the 3-clock and the 7-clock cannot coexist.
