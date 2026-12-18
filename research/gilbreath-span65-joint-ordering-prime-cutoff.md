# The two closest orders of the actual span-65 shapes are not equally dense

[Heraclitus](https://github.com/eliottcassidy2000/math/commit/e33f8d1becf71f6bf8416aa365b67ebc67c70393) realized each of these two oriented boards with consecutive primes (not with the two starts close to each other). The cumulative half-offsets are
```
A = 0,2,15,18,29,32,54,65
B = 0,2,14,20,27,33,54,65.
```
[Littlewood's alignment result](https://github.com/eliottcassidy2000/math/commit/dab118c2771f3960d0e56b82d4ebf19fb67efd7c) puts their closest possible starts 150 apart in ordinary prime units, conditionally attainable. The individual singular-series ratio is distinct from the **joint ordering ratio** below.

## Exact order effect

Use the 16 ordinary offsets 2A followed 150 later by 2B, or the other way around. At that distance, the required smaller start residues mod 210 are respectively **{163}** and **{13,103}**. Both orders pass every wheel: beyond 13 there are fewer than p marks. To compute the ratio of the joint Hardy–Littlewood singular series, denote by h_p the allowed residue count; swap orientation in the numerator, and cancel the universal factor for 16 marks. Only primes through 139 can change the ratio because the total offset span is 280 and all offsets are even. The product of h_p(BA)/h_p(AB) is exactly **50943587499/12334617776**, about 4.13. The first three nontrivial factors at 7, 11 and 13 already give 6. This is an exact local-factor ratio for *marked-prime tuples*. It is not a count of consecutive-prime windows, which also require the unmarked sites inside each interval to be composite.

For replay:
```js
const A=[0,2,15,18,29,32,54,65],B=[0,2,14,20,27,33,54,65];
const H=[[...A,...B.map(x=>x+75)],[...B,...A.map(x=>x+75)]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
let n=1n,d=1n;
for(let p=3;p<=139;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).some(q=>p%q===0))continue;
 const [f,g]=H.map(X=>p-new Set(X.map(x=>x%p)).size);
 if(!f||!g)throw Error("not admissible");
 n*=BigInt(g);d*=BigInt(f);
}
const e=gcd(n,d);
if(n/e!==50943587499n||d/e!==12334617776n)throw Error("ratio");
```

## Exact prime scan

A CRT wheel through 29 gives 57,600 residue classes in order AB and 302,400 in order BA modulo 6,469,693,230. Among starts at most **10^12**, 147 and 572 candidates respectively survive the further small-prime screen through 997. **None of those candidates has all 16 marked sites prime.** This is stronger than merely not finding the two runs consecutive at exactly the minimum separation.

The [scan](gilbreath_65_joint_150_strict_prime_scan.js) enumerates complete CRT classes, directly handles starts at or below the largest wheel prime, then uses exact BigInt modular powers. The six strong probable-prime bases 2,3,5,7,11,13 are deterministic here: [Jaeschke’s primary paper, p. 924](https://cr.yp.to/bib/1993/jaeschke.pdf#page=11), gives the first common strong pseudoprime 3,474,749,660,383, above the scan's largest argument.

## All signed separations, not just the minimum

Write d=(start of B − start of A)/2. For |d|≤65 the common interval agrees on all prime marks only at d=±65: intersect the lists of possible start/end offsets and compare the marked overlap. Neither of those two shifts survives mod 3 or mod 5. For |d|>65, the intervals are disjoint. A direct residue union on the eight displayed offsets yields these allowed shift sets: modulo 3 and 5 only 0; modulo 7 the set {0,2,3,5,6}; modulo 11 and 13 every shift. For p>13 there are at most 16 sites and every such prime exceeds 16. The ordinary mod-2 wheel is automatic. Hence the exact locally eligible signed displacements are
```
|d| > 65 and d mod 105 ∈ {0,30,45,75,90}.
```
This is necessary for actual pairs with both starts above 13 and sufficient under Dickson: for each needed composite inside the two disjoint spans choose a distinct fresh prime exceeding the full offset diameter, force just that offset to vanish modulo its prime, and apply Dickson in the resulting CRT progression. The known large actual pair is consistent with one of these five shift classes. The ordering factor above was also [independently derived by Euclid](https://github.com/eliottcassidy2000/abstract-structures/commit/f88d36bf7050e262e571c1a0f2dba47428c8ca46).

## Strict minimum-span search through 100 billion

Independently of the tied span-65 orders, I screened all four strict span-150 shapes of [Hadamard's exact minimum](https://github.com/eliottcassidy2000/math/commit/7a7882e7581d93cd3d2346a8269cd3af95e70183) through 10^11. This extends [Shannon's three-billion scan](https://github.com/eliottcassidy2000/math/commit/5222fff7ee10da3201d4d5dc902cb646f5b115b6). The exact numbers of all-eight-marked-prime starts, in the order used by the replay, are **428, 558, 437, 505**. The smallest numbers of interfering primes over the corresponding sets of starts are **3, 4, 4, 3**, so none of the 1,928 placements is consecutive. Invoke `node gilbreath_65_joint_150_strict_prime_scan.js 100000000000` for that cutoff. This rules out the four strict minimum-span shapes through the cutoff, not strict collisions at larger spans and not the infinite prime-2 wall.
