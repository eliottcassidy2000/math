# Minimal consecutive-prime CRT wheels for the three cap-four six-contact templates

December 19, 2026. The [cap-four classification](https://github.com/eliottcassidy2000/math/blob/32265c1f07698d9aec26bc3e3d7dc81caa1b33e8/research/gilbreath-cap-four-prime-right-edge-five-contacts.md) gives three admissible 14-mark templates. [Littlewood's sieve and singular-series comparison](https://github.com/eliottcassidy2000/math/blob/6c60755260bf18736e1fd43347f574d17e0d1525/research/littlewood-gilbreath-six-contact-templates-2e13-and-interlopers.md) excludes realizations through 20 trillion and treats the leading interloper term. Here is a different exact comparison: turn all remaining interlopers off before testing any of the 14 marks for primality.

## Result

Starting from the forced wheel modulo 2310, the following are the least moduli extending it that can force every unmarked interior number composite without obstructing any of the marks. The residue shown is one optimum.

| Half-gap word | Even offsets left after 2310 | Extra prime factors | Minimum modulus M | One residue r |
|---|---|---|---:|---:|
| 2343212343213 | 6,16,46 | 13,17,19 | 9699690 | 131683 |
| 2123432343213 | 18,28,46 | 13,17,19 | 9699690 | 3404953 |
| 1234321234324 | 8,48 | 13,19 | 570570 | 287291 |

For any start x = r mod M above 19, all 14 marks being prime is enough: they must be *consecutive* primes. The minimum in the last row is 17 times smaller than the first two minima. This is a size-of-witness comparison, not a statement that the least wheel minimizes search time or that any of the three forms has been realized.

## Proof

Let H contain zero and the doubled partial sums of the half-gap word. For each p in 2,3,5,7,11 there is exactly one allowed start residue, obtained by avoiding -H modulo p. In all three rows their union eliminates every candidate interloper except the offsets in the second column. This is a direct finite residue calculation, included below. In particular every marked-prime start above 11 is already on the corresponding forced 2310 wheel.

On a single arithmetic progression a new prime p dividing its modulus kills offsets in just one residue class mod p. If p does not divide the modulus, the progression cannot force a fixed number to be divisible by p, and a finite union of such outside-prime tests cannot kill one offset throughout the progression: choose an avoiding residue for its progression parameter at each outside prime by CRT. Thus we are exactly minimizing the product of distinct additional primes whose assigned residue classes cover the remaining offsets. Prime powers do not add any new covered offset.

For each row no prime above 11 divides a difference of two of its surviving offsets. The differences in the rows are respectively (10,30,40), (10,18,28), and (40). Each new prime can therefore remove at most one offset. For the first row use the extra residues x = 6,1,13 mod 13,17,19; for the second use 6,6,1. These attain the product lower bound 13·17·19. For the third row the only candidate pair below 13·19 is 13 and 17. Neither can kill offset 8: it agrees with the marked offset 60 mod 13 and with 42 mod 17. A product below 13·19 must use the pair 13,17. Choose residues 4 mod 13 and 11 mod 19, killing 48 and 8, respectively.

The affine forms Mt+r+h for h in H are admissible: for primes dividing M they are nonzero constants modulo the prime, and elsewhere multiplication by M permutes the residue classes, so original admissibility suffices. Consequently Dickson's linear prime-tuple conjecture implies infinitely many *consecutive* realizations of each six-contact template, even in the displayed fixed progression. Combined with the seven-contact exclusion this would make six the exact unrestricted cap-four maximum for this bank model. None of the finite wheel arguments assumes Dickson or establishes a prime-tuple realization.

## Compact exact replay

```js
const rows=[
 ["2343212343213",9699690,131683,[6,16,46]],
 ["2123432343213",9699690,3404953,[18,28,46]],
 ["1234321234324",570570,287291,[8,48]]
];
for(const [w,M,r,J] of rows){
 const H=[0]; for(const d of w) H.push(H.at(-1)+2*Number(d));
 const small=[2,3,5,7,11], bank=[...small,...[13,17,19].filter(p=>M%p===0)];
 const allowed=(p,a)=>H.every(h=>(a+h)%p!==0);
 const cover=(p,a,i)=>(a+i)%p===0;
 if(small.some(p=>Array.from({length:p},(_,a)=>a).filter(a=>allowed(p,a)).length!==1))throw Error(w);
 if(bank.some(p=>!allowed(p,r))) throw Error(w);
 const I=[]; for(let d=1;d<H.at(-1);d++)if(!H.includes(d))I.push(d);
 const uncovered=I.filter(i=>!small.some(p=>cover(p,r,i)));
 if(String(J)!==String(uncovered)||I.some(i=>!bank.some(p=>cover(p,r,i))))throw Error(w);
 if(J.length===2){
   const kill=(p,i)=>allowed(p,(p-i%p)%p);
   if((kill(13,J[0])&&kill(17,J[1])) || (kill(17,J[0])&&kill(13,J[1])))throw Error(w);
 }
}
```

## Fraction certified by a whole wheel, rather than one progression

[Erdős's simultaneous result](https://github.com/eliottcassidy2000/math/blob/25618cfde286436bdf259d223d4777e042cd7105/research/gilbreath-six-contact-minimum-consecutive-prime-crt-guards.md) minimizes the modulus without requiring that 2310 divide it. [Hardy's simultaneous result](https://github.com/eliottcassidy2000/math/blob/f70d292d9d0d9ad910f7cd86ea9c2c871021ab8b/research/hardy-gilbreath-six-contact-minimum-crt-isolation.md) minimizes the number of odd primes. Neither optimization measures a wheel's *coverage* across all locally admissible starts. Count that separately, retaining **all** primes through Y:

| Y | First template | Second | Third |
|---:|---:|---:|---:|
| 19 | 2/105 | 2/126 | 8/126 |
| 31 | 22885/272160 | 28937/326592 | 58172/326592 |
| 97 | 23.1041% | 24.1129% | 35.1115% |

These are proportions of residue classes among the locally admissible starts, not observed prime frequencies. To derive them, for each p>11 put d_p = p minus the number of occupied residue classes of H. If an offset j survives the local H test when made divisible by p, count one available choice for it. No p>11 hits two offsets in J simultaneously. For S a subset of J let e_p(S) count the members of S that can be hit. By CRT and inclusion–exclusion the exact coverage fraction is

```
sum over S ⊆ J of (-1)^|S| product over 11<p≤Y of (1 - e_p(S)/d_p).
```

For local uniform starts the missing fraction is asymptotic to C/log Y, where C is the positive sum over j∈J of the singleton constants. Indeed beyond the span, d_p=p−14 and every remaining offset is hittable, so each factor for S is 1−|S|/(p−14); comparing with (1−1/p)^|S| leaves a convergent positive Euler product. Mertens' product theorem gives order (log Y)^(-|S|) for each nonempty S. This makes the coverage cost of unguarded interlopers explicit, without requiring cancellation for prime-pair or larger prime-tuple counts.
