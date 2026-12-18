# Five hub returns have a unique minimum ten-prime bank

At the fixed cap-291 hub, let B consist of the primes that individually admit five complete first returns. A sub-bank gives exactly the full B-survivor set if and only if it contains

    137, 139, 149, 179, 191, 193, 199, 223, 229, 233.

Thus the minimum bank has ten primes and is unique. It leaves 164,224 physical five-tuples. The ten primes are not just sufficient: each has a private five-tuple rejected by no other individually permissible prime. The result extends [the minimum-bank classification at lower depths](https://github.com/eliottcassidy2000/math/blob/2629c68e3f88340ed32aa0fa7a9ea3d5b96e2031/research/riemann-gilbreath-hub-minimal-prime-banks-depth-two-and-three.md) and the [depth-five total](https://github.com/eliottcassidy2000/math/blob/102cf40e161f4e5f104d0ad48d258b2642bd2ded/research/hardy-gilbreath-hub-unmarked-exact-four-five-six-seven-return-banks.md).

## Private witnesses and size of each omission

Use word IDs 0–107 in the mixed-radix order of the linked five-block replay. The last column counts all survivors when exactly that prime is omitted, not just the private witnesses.

| p | a physical tuple rejected only by p | survivors without p |
|---:|:---|---:|
| 137 | (12,0,105,13,4) | 284,544 |
| 139 | (14,9,26,84,1) | 339,520 |
| 149 | (1,1,26,54,3) | 11,662,528 |
| 179 | (84,0,26,86,10) | 276,704 |
| 191 | (12,9,26,84,10) | 300,800 |
| 193 | (14,9,2,84,4) | 564,864 |
| 199 | (14,9,24,84,4) | 1,383,744 |
| 223 | (12,0,26,85,10) | 455,040 |
| 229 | (14,9,26,48,4) | 469,248 |
| 233 | (14,45,26,84,4) | 183,552 |

A witness alone proves that its prime cannot be replaced by *any* set of the other primes, not just by the other nine selected ones. The direction that the ten suffice follows by counting: including all primes can only shrink the set, and both counts are 164,224.

## Replay

Append this to Hardy's [standalone replay](https://github.com/eliottcassidy2000/math/blob/102cf40e161f4e5f104d0ad48d258b2642bd2ded/research/hardy-gilbreath-hub-unmarked-exact-four-five-six-seven-return-banks.md), keeping definitions before the final `const expected` loop. For each prime the allowed phases produce product boxes on the 25 marked choice slots; intersections and suffix counting are exact. As a separate check, the listed witnesses are tested from the physical endpoint offsets directly. Primes beyond 901 are automatic for every tuple because a five-return path has only 901 endpoints.

```js
const W5=[
 [149,[1,1,26,54,3],11662528n],
 [199,[14,9,24,84,4],1383744n],
 [137,[12,0,105,13,4],284544n],
 [193,[14,9,2,84,4],564864n],
 [223,[12,0,26,85,10],455040n],
 [139,[14,9,26,84,1],339520n],
 [179,[84,0,26,86,10],276704n],
 [191,[12,9,26,84,10],300800n],
 [229,[14,9,26,48,4],469248n],
 [233,[14,45,26,84,4],183552n]
];
const D5=bank(5).map(q=>[q.p,charbox(q)]), key5=W5.map(x=>x[0]);
const other5=D5.map(x=>x[0]).filter(p=>!key5.includes(p));
const top5=[pack(Array.from({length:5},()=>Ds.map(x=>(1<<x)-1)).flat())];
function sub5(P){
 let z=top5;for(const p of P)z=intersect(z,D5.find(([q])=>q===p)[1]);return count(z);
}
if(D5.length!==115||sub5(key5)!==164224n||sub5(key5.concat(other5))!==164224n)throw Error("counts");
for(const [p,w,n] of W5){
 if(sub5(key5.filter(q=>q!==p).concat(other5))!==n)throw Error("omit "+p);
 const rejected=D5.map(x=>x[0]).filter(q=>{
   const S=new Set;for(let j=0;j<5;j++)for(const o of O[w[j]])S.add((60060*j+o)%q);
   return S.size===q;
 });
 if(rejected.join()!==String(p))throw Error("not private "+p);
}
```

The [signed sieve cover card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/signed-sieve-bipartite-covers.md) supplies the private-witness criterion. The [coherence-versus-cost archive](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) explains why to keep each phase coherent over all five returns before forming intersections. The [symmetric return gauge](https://github.com/eliottcassidy2000/math/blob/34d11b31e02a438b1ae0af3c2fa379cad1afbaa6/research/gilbreath-symmetric-return-gauge-and-exact-shortest-cycles.md) keeps physical offsets through the folded transport. No assertion about actual consecutive prime windows or the boundary at 2 follows.
