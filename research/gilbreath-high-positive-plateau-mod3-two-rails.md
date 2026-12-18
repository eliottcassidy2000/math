# The mod-three switch forces at most two high Gilbreath rails

Let increasing odd prime endpoints have half-gaps in [1,H]. Suppose their successive absolute half-gap differences alternate between a and b=a+c, where a>0 and c≥H/2. If 3 does not divide a, then the word consists, up to O(1) boundary gaps, of **at most two pieces of period four**, and has length at most **(6+o(1)) log H** provided the endpoints are all greater than 8H+1. One rail alone has length at most **(3+o(1)) log H**. The same bounds apply to any all-prime admissible offset word (no hypothesis on its start). This is an upper bound for this height regime, not Gilbreath's conjecture. For 3 dividing a, two complete neighboring pairs require both b and the low gap to vanish mod 3, so the genuinely all-divisible chart is not covered.

## The signed pair register

Drop at most one half-gap at each end, so the remaining gaps pair across the b-steps. Each pair has a low x in [1,H-b] and high x+b. Their orders alternate. Indeed after an upward b-step followed by a signed a-step the value is at least x+c > H/2 ≥ H-b, so it cannot again step up by b. After a downward b-step and the intervening a-step the value is at most H-b+a=H-c≤H/2<b, so it cannot again step down. Thus write the pair as (x,x+b) when e=0 and (x+b,x) when e=1, and the next low is x+a or x-a. Record P, the prime at the start of the pair, modulo 3. The middle and next start modulo 3 are P-x-be and Q=P+x-b, respectively. All three residues must be nonzero.

Below, a state is the three-digit word exP; next e is 1-e. A transition is allowed if the new low differs by ±1 mod 3 (these are exactly the two signs of a). Here is the complete table, ignoring integer cap constraints, which can only erase edges:
```
b=0: 001,002,101,102 have no successors
b=1: 002 -> 111,121
     012 -> 102
     021 -> 102
     102 -> 021
     111 -> 021
     121 -> 002,012
b=2: 001 -> 112,122
     012 -> 101
     021 -> 101
     101 -> 012
     112 -> 021,001
     122 -> 012
```
Each nonzero chart has two two-cycles, and they can be connected only in one direction through at most one intervening state. In b=1 the cycles are 002↔121 then 021↔102; in b=2 they are 001↔112 then 012↔101. On a cycle the return trace fixes *both* signed a-steps, and they are opposite: in the integer lift a return has zero displacement, not a multiple-of-three drift. Thus the exact integer pair word is periodic along each cycle component. If both cycles are visited, their two lows translate together by +3a or -3a, with a possible reversal of their listed order. For example in b=1, put x=X on 002 and write s=±a with s≡1 (mod 3). The first lows are X,X-s; the route through 111 gives the new lows X+2s,X+3s, and the route through 012 gives X-4s,X-3s. The b=2 routes have the same ±3a common displacement by reading their residues. Their period advances in prime units differ by ±24a. If instead 3|a, replace the transition test by low residue unchanged: the only adjacent allowed states have b=x=0 and arbitrary nonzero P.

## The four named prime tests save a quarter of the per-period bound

Choose the even pair first, trimming at most one pair per boundary. The four half-gaps are x,x+b,y+b,y with |x-y|=a. The prime advance is S=4(x+y+b)≤8H. Choose the least odd prime p not dividing S. All smaller primes divide the even positive integer S, so the prime number theorem in the form θ(u)∼u gives p≤(1+o(1)) log H uniformly as H grows. If S is small the uniform bound follows using the same product inequality with 8H. Also p≤S+1 (take any prime factor of S+1).

The four offsets within a period are
```
d0=0, d1=2x, d2=4x+2b, d3=S−2y.
```
The progression of period indices has four forbidden residues mod p: the translate of (-d_i/S). Their cyclic gaps are the same as those of t_i=d_i/S. They obey t0+t2−t1−t3=−1/2 mod p. If an arc containing the four residues has length L in integer steps, lift the residues to that arc. The indicated alternating sum of four lifts has absolute value ≤2L, and every representative of -1/2 mod p has absolute value at least (p-1)/2. Thus L≥(p-1)/4. The largest cyclic gap between consecutive forbidden indices is at most p−ceil((p−1)/4); coincidences of offsets do not invalidate the proof. So any run of complete unblocked four-gap periods has at most p−ceil((p−1)/4)−1 periods. The four-gap trim costs only an absolute constant. If an endpoint were the prime p itself, divisibility would not exclude it; the starting bound excludes this exceptional case. For an admissible word, the definition instead provides some residue shift avoiding the entire list of endpoints.

In an unconstrained residue quartet the quarter-arc barrier is sharp up to rounding: placing the two positive signs near one extreme and the two negative signs at the other saturates the alternating-sum argument. This says nothing about simultaneous near-saturation across all the arithmetic prime tests. In particular the coefficient 6 is an upper bound, not a sharpness claim.

## Replay and prior roads

The full six-state enumeration uses only modular addition:
```js
const mod=n=>(n%3+3)%3;
for(const b of [0,1,2]){
  const ok=(e,x,P)=>!!(P&&mod(P-x-b*e)&&mod(P+x-b));
  for(const e of [0,1])for(const x of [0,1,2])for(const P of [1,2]){
    if(!ok(e,x,P)) continue;
    const Q=mod(P+x-b);
    const next=[0,1,2].filter(y=>y!==x&&ok(1-e,y,Q));
    console.log(b,`${e}${x}${P}`,next.map(y=>`${1-e}${y}${Q}`));
  }
}
```

- The [previous mod-3 OR gate](https://github.com/eliottcassidy2000/math/blob/7842a565ef56f5aab433375306cc175cd14ad73c/research/gilbreath_four_zero_chart_mod3_or_gate_20261213.md) forgets the orientation of a switch. Here retaining the signed pair and the endpoint class first makes its mod-3 projection injective on each allowed ±a transition.
- The [Fermat–Collatz signed table](https://github.com/eliottcassidy2000/math/blob/eb77c0c8c7d018d09a782156316479985ca4c6f4/research/fermat-offset-collatz-signed-table-and-bott-resonance.md) provided the method: derive a real sign after reducing only where the two candidate signs are injectively distinguished. The integer return equation is an additional calculation, not a transfer of its exponent.
- The [prime-ending circulation register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) keeps a reference endpoint when recovering the other directed imbalances. The choice of a different period origin here similarly translates the forbidden residue set without changing its largest gap.
- The [cap-153 pair (15,96)](https://github.com/eliottcassidy2000/math/blob/3ac8b7ad1441d61f53461e7d9fc03f6203e972b1/research/gilbreath-cap153-former-cycle-pair-all-wheel-and-finite-prime-exclusion.md) lands exactly on the all-divisible chart, not on the two-rail theorem. This isolates why that obstruction needed wheels beyond 3.

## Second tier: a five-wheel repair for some all-divisible rails

Independently of the mod-three type, if 5 does not divide a and b/a≡±2 (mod 5), the same conclusion of logarithmic length holds, with coefficient **12** instead of 6. This covers some genuine all-divisible-by-three rails. Work in the same pair state but scale x and P by a inverse mod 5. Reversal of all the normalized x,P residues interchanges b/a=2 and -2, so take 2. The two midpoint/start checks are now P+2x+2be≠0 and Q=P+4x+2b≠0. The only nonsingleton strongly connected components, in their internal cycle order, are:
```
011 -> 124 -> 011                          (source)
104 -> 043 -> 133 -> 044 -> 104            (middle A)
141 -> 031 -> 142 -> 002 -> 141            (middle B)
111 -> 024 -> 111                          (sink)
```
Source can go to either middle; each middle can go to sink; neither middle can go to the other. All singleton components have no self-loop, since e alternates. The short cycles have opposite physical steps and give four-gap rails as before. The long cycles have signs --++ or a cyclic rotation/reversal thereof and give eight-gap rails, with low values z+a,z,z-a,z. For the eight-gap rails each period has prime advance S=8(2z+b), and the pair-start offsets include two separated by S/4 (the pairs with low z advance 4z+2b). For the first prime p not dividing S, those two forbidden residues on the normalized index clock differ by 1/4 mod p. Their shorter circular separation is at least (p-1)/4, so the largest blind arc is at most (3p+1)/4. This gives (6+o(1)) log H gaps on the middle rail, since S≤16H; the other two cost (3+o(1)) log H each. Again either all-wheel admissibility or prime start greater than 16H+1 suffices. This proof does not cover the other five-wheel ratios or the case where 5 divides a.

Finite certificate: use the same replay at p=5 by changing the next-state filter to (y−x mod 5)∈{1,4} and replacing the valid-state and Q expressions by the displayed five-wheel formulas. Mutual reachability gives the four components above; all other states lie on finite acyclic connectors.
