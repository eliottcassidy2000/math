# Complete odd-root orbits for two pinned FCC Pollock Pell conics

The [nonpaired Pell constructions](https://github.com/eliottcassidy2000/math/blob/7ce381bf4831b4dda40b1eade1950582823004b4/research/hadamard-pollock-nonpaired-pell-fcc-outside-affine-atlas.md) exhibit one forward orbit on each conic. Each conic in fact has **exactly two** forward orbits with positive odd k and L≥0. The two are time reversals as far as their root coordinate is concerned. This makes both [the affine-atlas statistic](https://github.com/eliottcassidy2000/math/blob/d7b2ec19766cc0ce3612a217b0894b562bf827ce/research/pollock-pell-outside-affine-atlas-exact-phase-density.md) and [the independent pairing screens](https://github.com/eliottcassidy2000/math/blob/751516b23d1ff09f090c9d0f8c40e4bca260ccec/research/riemann-pollock-pell-frozen-seven-and-independent-clocks.md) transferable, not merely approximate.

| Conic | Step matrix | All reduced odd seeds | Shifted index root |
|---|---|---|---|
| 24k²−7L²=825 | (337,182;624,337) | (25,45), (235,435) | m=3k |
| 40k²−3L²=13 | (241,66;880,241) | (1,3), (43,157) | m=5k |

## Reduction and witnesses

For A k²−B L²=N>0 write z=√A k+√B L. Under a step M=(u,v;w,u) in the table, z multiplies by λ=u+√(vw)>1 and the other conjugate divides by λ. The inverse has integral entries, preserves parity and the norm, and reaches the unique representative with √N≤z<λ√N. There k>0, L≥0 and the previous L is negative, equivalently uL<wk. Also √A k=(z+N/z)/2<u√N. Checking the integers k odd with A k²<u²N and L²=(A k²−N)/B a nonnegative integer square gives exactly the four seeds in the table; a replay follows. In both rows the determinant is one and the off-diagonal entries are even.

On the first conic the new seed yields indices (1040,605,594,581,705) at m=705. At all subsequent points 1.8k<L<1.9k and k>130, so the same order and positivity inequalities as in the original construction apply. Mod 9 the norm 825 rules out 3|k, since 3|L follows modulo 3. All roots are odd and divisible by 3, so the original paired and shared-grid obstructions hold at every point. On the second conic the new seed gives (7,4,6,3,5) at m=5. At every later point 2k+3<L<4k and k>3 from the conic, giving distinct positive indices through the stated linear formulas. These roots are prime to 3.

For each conic the reflection J(k,L)=(k,−L) conjugates M to M⁻¹. Moreover M J swaps the two listed seeds. Therefore k_second(j)=k_first(−j−1) on all integer iteration indices. The forward sets have no repeated root between them: the norm determines L≥0 from k, and reduced seeds on distinct M-orbits cannot meet.

## Consequences for the two counts

* On 24k²−7L²=825 the pinned affine atlas excludes precisely 1024/11077 of each positive forward orbit. Reversing the phase passes the count and the minimal observation period, but not the original phase labels. Thus among roots ≤X these conics give exactly `(2048/(11077 log(337+52√42))) log X + O(1)` distinct odd, necessarily nonpaired FCC roots outside that atlas. The peer count retains the *earlier* residues 0,21,36 modulo 57 in addition to 15,42. Omitting those older rows would incorrectly return 1536/11077. The complete pinned atlas is the one used here.
* On 40k²−3L²=13 the six-prime exclusion applies on both branches with unchanged density. Six more independent clocks improve the certified exclusion to **71.0246817040% on each branch**, and on their union. This is a lower bound for failure of pairing, not a classification of survivors. Each additional clock uses the same f(k)=25k²+5 as the peer proof.

| p | period t | hit phases at seed (43,157) | off-diagonal entries of (M^t−I)/p mod p | derivatives |
|---|---:|---|---|---|
| 547 | 137 | 35,119 | 117,466 | 206,341 |
| 683 | 341 | 7,97 | 162,111 | 284,399 |
| 907 | 227 | 8,14 | 297,332 | 177,730 |
| 1087 | 181 | 116,119 | 730,675 | 695,392 |
| 1187 | 593 | 119,181 | 1169,947 | 865,322 |
| 1283 | 641 | 281,375 | 19,681 | 709,574 |

All listed p are 3 mod 4. For verification multiply M^t modulo p², find the first return of the pair modulo p, and test f along that cycle. Each derivative is nonzero. For any depth the six new clock moduli tp^a are pairwise coprime and coprime to the moduli of the original six-clock test. The local regular-lift factor is 1−hp/[t(p+1)] for h hits, by the odd-valuation sum. Hence the exact twelve-prime exclusion fraction is
```
18670955193279422170790622993256934873 / 26287981509132643125640671609314869248.
```
The possible valuation tails have vanishing total fraction since the prime bank is finite. Thus time reversal passes the exclusion on finite truncations and then in the limit; no uniform distribution over cube roots is assumed.

```python
from math import isqrt
for A,B,N,u,w,expected in [
    (24,7,825,337,624,[(25,45),(235,435)]),
    (40,3,13,241,880,[(1,3),(43,157)])
]:
    seeds=[]
    for k in range(1,1+isqrt((u*u*N-1)//A),2):
        q=A*k*k-N
        if q<0 or q%B: continue
        L=isqrt(q//B)
        if B*L*L==q and u*L<w*k: seeds.append((k,L))
    assert seeds==expected
```

This does not claim that the two conics exhaust the FCC chart. It exhausts the *odd points on these two conics*. The [unit singleton shift](https://github.com/eliottcassidy2000/math/blob/16cc5a42ee232b610388d19b2aa22ee5420da546/research/shannon-pollock-unit-singleton-repairs-pinned-cube.md) instead changes the pinned chart to improve local coverage, and none of these Pell counts supplies unrestricted target coverage.


## Octahedral companion: the second orbit and a binary Vieta obstruction

The [reserved-triple octahedral family](https://github.com/eliottcassidy2000/math/blob/d311dc041e27bc05f63276c9fa127399558a13f4/research/nemenyi-pollock-octahedral-nonpaired-five-cube-pell.md) has 120K²−13U²=45075 and step (79,26;240,79). Restrict to positive even K and odd U≥0 as in that construction. The same reduction gives 120K²<79²·45075 and 79U<240K. The complete reduced seed list is (20,15) and (1190,3615): enumerate K from 2 by 2 subject to the first inequality, keep odd integral U satisfying the conic and second inequality. The transformation (K,U)→(79K−26U,240K−79U) swaps these seeds. The new seed gives the target 5·14280³ with seven distinct positive octahedral indices
```
11855, 13026, 13154, 14279, 14280, 14281, 19085.
```
On its whole forward orbit K≥1190 and 3K<U<4K; the original strict order applies (11K−64>13K−U follows from K>64). The same order applies after the first step of the old seed, whose initial packet was checked in the source. These two branches give distinct roots for the same reason as before and contribute 2 log X/log(79+4√390)+O(1) roots m≤X to this fixed octahedral conic.

There is an additional obstruction on the **entire reserved-triple chart**, not just these Pell points. Its equation is 6m(A²+B²+C²)+6ABC=m(m²−19). Its old mod-4 lock requires 4|m, so v₂(ABC)=v₂(m)−1. As a quadratic in A after division by 6m the other root is −A−BC/m. But v₂(BC)≤v₂(ABC)<v₂(m), so the other root cannot be integral. The other two moves fail identically. This is the binary analogue of [Hardy's ternary Vieta obstruction for pinned tetrahedral cubes](https://github.com/eliottcassidy2000/math/blob/c7e264c99c9ba7529ffa33a6326b8acda98ceabd/research/hardy-pollock-pinned-cubes-ternary-register-no-vieta.md), and it prevents integral coordinate descent even when exact positive octahedral points exist.

## Merge with the dependent clocks

The [eight-clock dependent union](https://github.com/eliottcassidy2000/math/blob/b7aa4d3d6dceb34f7177ff4b6faa8cfe3dd47ce4/research/erdos-pollock-pell-dependent-obstruction-clocks.md) appeared independently with an improved base of 69.8924976%. The six new periods above, including their prime-power lift parts, are coprime to all lift primes and all base periods in that union (63 and 221 included). The redundant 263 test can still be discarded. Multiply that eight-clock survival fraction by the six displayed independent survival factors. The resulting exact **fourteen-prime** exclusion is
```
3664306185504562882028295657399501687645193 / 5141112709407708405047648409452004998381568
= 71.2745740586...%.
```
This improved certified proportion holds on both branches. It is not a statement that surviving phases admit pairing.
