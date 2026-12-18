# Distinct masses impose a reciprocal-pair budget on dark phases

Let a genuinely p-periodic positive mass word have **pairwise distinct** masses, p≥3. At a pole of finite oscillation denominator d≥2, let z be the number of phases having a zero. Then

    z ≤ min(p, floor((dp + 2 + floor((p−1)/2))/4)).

In particular no clock with p≥4 pairwise distinct masses can mark **every phase** at denominator two or three. At denominator two the bound is attained at p=8 and 11. At p=6 a geometric conflict sharpens the formula from four to three, and three is attainable. The earlier [three-phase all-distinct result](https://github.com/eliottcassidy2000/math/blob/c1844f49cfae6009c4c2c2411930f19b168fd501/research/littlewood-tournament-clock-three-phases-denominator-three-and-four.md) has a separate stronger threshold there.

## Short gaps use disjoint material phases

Write a_j=2−λm_j. The solution's zero set repeats across dp sites, and there is at most one zero in each phase: a nonidentity elliptic power cannot preserve a real line, as in the [mixed-phase compression](https://github.com/eliottcassidy2000/math/blob/62e48b632317004453aa213d0bed2028979b681b/research/cauchy-tournament-clock-mixed-phase-dark-pole-compression.md). For z>0, look at the z circular gaps between those zeros in a  dp-site cycle. All are at least two. Let n₂,n₃ count the gaps of lengths two and three.

A length-two gap starting at j forces a_(j+1)=0. Its midpoint phase determines its starting phase, so by distinctness n₂≤1. A length-three gap forces a_(j+1)a_(j+2)=1. Two different such gaps cannot share an interior phase: if they did, the shared coefficient would prescribe the same reciprocal at both other phases, forcing those phases equal. The two ordered interior pairs cannot be the same pair reversed, because they follow the cyclic orientation on p≥3 phases; if they are identical in order the starts have the same phase, which is excluded. The length-two midpoint is not in a reciprocal pair. Therefore

    n₂+2n₃ ≤ p,    dp ≥ 4z−2n₂−n₃.

Maximize 2n₂+n₃ using n₂≤1 to get the result. The mechanism differs from [the unrestricted trace-zero density calculation](https://github.com/eliottcassidy2000/math/blob/80dc2420fcad677a7d89abedc77d07a172cb3a89/research/tournament-clock-sharp-half-period-dark-site-deficit.md): it prices each short three-gap as a named pair of *different* material phases. It makes no claim that the bound is sharp for every p or d.

## Sharp examples and one obstruction

At p=6,d=2, reaching four phases would force n₂=1,n₃=2 and the fourth gap of length four. Put the two-gap first. The orders (2,3,3,4) and (2,4,3,3) repeat a starting phase; (2,3,4,3) repeats an interior phase of its reciprocal pairs. Thus at most three phases occur.

The following exact profiles show attained counts (p,z)=(6,3),(8,5),(11,7) at λ=1 and trace zero. The coefficient strings are indexed by phase 0 first, so the recurrence starts at the second entry a_1. All are rational, distinct and below 2, hence the masses 2−a_j are positive and pairwise distinct. The eight-clock has gaps (2,4,3,3,4), and the eleven-clock has gaps (2,4,3,3,3,3,4). For example the internal coefficients (a,b,c) in a four-gap satisfy abc=a+c; taking b=1/a+1/c makes the intended gap possible, and the transmission ratio across it is −a/c. The replay below verifies closure and every zero directly, independent of that construction.

```js
const profiles={
  "6": [
    [
      -3,
      4
    ],
    [
      -2,
      1
    ],
    [
      -5,
      6
    ],
    [
      -3,
      1
    ],
    [
      -7,
      12
    ],
    [
      -4,
      1
    ]
  ],
  "8": [
    [
      -1,
      2
    ],
    [
      0,
      1
    ],
    [
      -3,
      1
    ],
    [
      -1,
      3
    ],
    [
      -13,
      4
    ],
    [
      -4,
      1
    ],
    [
      -3,
      4
    ],
    [
      -2,
      1
    ]
  ],
  "11": [
    [
      -1,
      6
    ],
    [
      0,
      1
    ],
    [
      -3,
      1
    ],
    [
      -1,
      3
    ],
    [
      -13,
      4
    ],
    [
      -4,
      1
    ],
    [
      -1,
      4
    ],
    [
      -5,
      1
    ],
    [
      -1,
      5
    ],
    [
      -31,
      6
    ],
    [
      -6,
      1
    ]
  ]
};
const target={6:[0,4,8,12],8:[0,2,6,9,12,16],11:[0,2,6,9,12,15,18,22]};
for(const [k,A] of Object.entries(profiles)){
 const p=+k,Q=60n;
 const C=A.map(([x,y])=>{if(Q%BigInt(y))throw Error('denominator');return BigInt(x)*(Q/BigInt(y));});
 if(new Set(C).size!==p||C.some(x=>x>=2n*Q))throw Error('not distinct positive masses');
 let a=0n,b=1n;const z=[0];
 for(let j=1;j<=2*p;j++){[a,b]=[b,C[j%p]*b-Q*Q*a];if(a===0n)z.push(j);}
 if(String(z)!==String(target[p])||b!==-(Q**BigInt(2*p)))throw Error('zero record');
 // The return maps a nonzero real vector to its negative after two periods.
 // For determinant one this forces the one-period trace to be zero.
}
```
