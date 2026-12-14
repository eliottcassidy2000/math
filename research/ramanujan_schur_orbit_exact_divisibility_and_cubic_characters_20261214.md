# Divisibility is the exact Schur packing test on an odd doubling stratum

The [kernel-lift proof](https://github.com/eliottcassidy2000/math/blob/1ab02759b9397772385581746e1c7b3b43b4c429/research/satake_mixed_prime_schur_orbit_lift_and_delayed_doubling_20261214.md) lifts a good prime's perfect packing through mixed strata. [Explicit cube-root packets](https://github.com/eliottcassidy2000/abstract-structures/commit/e1430a64abcae7b627bdad425bff0649ca3315fe) bypass the search when a primitive cube root has nontrivial doubling class. The missing case is when the quotient has a factor three but every actual cube root already lies inside the doubling subgroup. A cubic **character** of the quotient does not require an order-three representative upstairs.

## Exact theorem

Let d>1 be odd and ord_d(2) odd. Set Q=(Z/d)^×/<2>. Then Q admits a partition into disjoint Schur triples of distinct doubling orbits **if and only if 3 divides |Q|**. More strongly, for **every** nontrivial cubic character on Q and either ordering of the two nonidentity colors, there is a unit x with 1+x also a unit, for which 1,x,1+x have the three specified colors. The partition is obtained by translating this one triple by the kernel of the character. Unlike the bare divisibility lower bound, this construction also identifies which transversal is needed.

Necessity is the number of vertices. For sufficiency choose a surjective character χ:Q→μ₃; it exists by the finite abelian group decomposition. Pull back to units modulo d and factor by CRT into local characters. Odd doubling order excludes 3 dividing d (2 has order two modulo 3). For p≠3 the principal p-power kernel is a p-group, so each cubic character component factors modulo p. Nontrivial components require p=1 mod 3. Below 19 the eligible primes are 7 and 13, but 13 is impossible since 2 has even order there (2^6=−1). If only the 7 component were nontrivial, it would not kill 2, since 2 generates the order-three subgroup of F₇^× and is not a cube. Thus at least one nontrivial component is at p>=19.

For any nontrivial cubic character η of F_p and target pair (u,v) in μ₃², let N count y≠0,−1 with η(y)=u and η(1+y)=v. Expanding the two three-term character indicators gives nine Jacobi sums. The trivial-trivial term is p−2. The four terms with exactly one nontrivial factor have magnitude 1 by summing a nontrivial character with a single nonzero argument removed; the two inverse-pair terms also have magnitude 1 by the substitution y/(1+y). The two remaining terms have magnitude √p: for nontrivial factors and nontrivial product, the Jacobi sum is the quotient of their two Gauss sums by the Gauss sum of the product (expand the product and group by the sum of the arguments); each nontrivial Gauss sum has magnitude √p by additive orthogonality. The change from 1−y to 1+y only multiplies by a unit character value. Consequently 9N>=p−8−2√p>0 for p>=19. This is the same order-three cyclotomy that [Katre–Rajwade, §3](https://www.mscand.dk/article/download/12026/10042) express via a quadratic norm, but positivity here needs no exact evaluation.

Choose x=1 at every other prime and use the surjective pair map at the selected prime to correct the resulting two character values to the desired colors. CRT lifts x, and both x and 1+x are units. If K=ker χ in Q, then for every representative k of K the residues k,kx,k(1+x) form a Schur triple. For each of the three colors, multiplying a single representative by the kernel runs through that color exactly once. This proves the partition.

## Two cases the good-prime condition need not catch

- **919 is prime:** 2 has exact order 153 (check powers 153,51,9), so Q has six classes. Every actual cube root lies in <2>, so no true primitive root can serve as the three-cycle in the quotient. Instead the cubic character a↦a^306 gives colors 1,52,866 on (1,10,11). Multiplicative translates by its order-two kernel give the complete two-triple partition. The character succeeds even though the order-three subgroup upstairs is invisible.
- **511=7·73:** ord_7(2)=3 and ord_73(2)=9, so the three strata contain 2,8,48 odd orbits respectively. The mixed unit stratum has a perfect partition although neither pure stratum does. The independent [mixed-root certificate](https://github.com/eliottcassidy2000/math/blob/091c29fd9ec6207a6bf38ce9dc0990116e20bf13/research/mixed_cube_root_schur_packets_and_gcd511_sharp_20261214.md) attains the short-hop upper bound; here is a different, structured character certificate. Use the sum modulo 3 of the discrete log to base 3 modulo 7 and twice the discrete log to base 5 modulo 73. Both local logs of 2 are 2, so their sum with these weights vanishes. The base triple is 1+17=18; its three colors are 0,1,2.

  Keep fifteen kernel translates: the least orbit representatives for their multipliers are 11, 19, 27, 43, 45, 75, 79, 83, 93, 107, 109, 117, 123, 125, 255. Replace the identity translate by the two CRT-separated triples 365+147=1 and 73+455=17 (mod 511). They use the two pure-7 orbits and two pure-73 orbits. Cover the six remaining pure-73 orbits by 448+336=273 and 490+434=413. The only unused orbit is the doubling orbit of 9, which contains 18. Thus 19 disjoint triples cover 57/58 odd orbits, versus at most 18 if all three strata are kept separate. The [short-hop bound](https://github.com/eliottcassidy2000/math/commit/5813ae3adf3ccc94f16ac886cf287054caeb969f) gives exactly (m+1)/2−10 routes for either cap, for every odd m in the terminal-gcd model with g=511.

This is an exact theorem for one odd unit stratum and a cross-stratum certificate at 511. It does not classify arbitrary mixtures of incomplete strata or prove that every optimal short route decomposes into Schur packets. Independent finite replay searched the qualifying 41 odd moduli through 3001.

```js
const d=511, rep=Array(d).fill(0), roots=[];
for(let x=1;x<d;x++)if(!rep[x]){
 roots.push(x);let y=x;do{rep[y]=x;y=2*y%d}while(y!==x);
}
const K=[11,19,27,43,45,75,79,83,93,107,109,117,123,125,255];
const triples=[...K.map(k=>[k,17*k%d,18*k%d]),
 [365,147,1],[73,455,17],[448,336,273],[490,434,413]];
const used=new Set(triples.flat().map(x=>rep[x]));
if(roots.length!==58||triples.length!==19||used.size!==57||
 triples.some(([a,b,c])=>(a+b-c)%d!==0)||
 roots.filter(x=>!used.has(x)).join()!=="9")throw Error("certificate");
```
