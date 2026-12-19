# The exact five-adic zero-phase autocorrelation

The [five-adic lift](https://github.com/eliottcassidy2000/math/blob/38841c881f220a1eb28ee7f03375330f9b54fe91/research/euler-chan-pak-uniform-return-five-adic-split.md) gives individual root counts, and the [equal-step triple law](https://github.com/eliottcassidy2000/math/blob/612cfc986d1bfe8d83b778ded3158da93e252a9d/research/chan-pak-cubic-clock-equal-step-smith-defect.md) tracks arithmetic progressions of roots. The entire pair-difference histogram also stabilizes, starting at precision 125. This describes local divisibility, not prime attainment.

Fix k≥3 and work modulo L=31·5^(k−1). Let R be the time positions where a single count vanishes mod 5^k, and A(d)=|R∩(R−d)|. The full nonzero autocorrelation histograms are:
```
                     number of lags d with A(d) equal to
                       1        5       10       15
interval–interval    120       10        4        1
interval–Paley        20        1        0        0
Paley–Paley           20        1        0        0
```
All remaining lags are zero. The exact additive energies Σ_d A(d)^2 are respectively 995, 45, 45. More generally every positive autocorrelation moment is constant across k≥3 in these fixed normalizations.

## Why it stabilizes

Modulo 5, the projective clock runs through all 31 points, and the zero read is a six-point line. As in the [projective phase law](https://github.com/eliottcassidy2000/math/blob/4f7b72463ee7b1121e0d88c276f4202d8c9ed320/research/chan-pak-tribonacci-return-projective-root-phases.md), the line and its translate by any nonzero projected shift meet in exactly one point. Thus every nonzero base distance mod 31 identifies one ordered pair of distinct root bands; lifted pairs from different ordered band pairs cannot collide.

There are five simple bands, each contributing exactly one lift. In the interval–interval clock there is also a singular band consisting of two different cosets of the subgroup H of order 5, each with 5 roots. The two cosets are different modulo H because their residues in the local parameter are ±1 modulo 5. In the other two clocks this band contributes no roots.

* For nonzero base distances, there are 20 ordered simple–simple pairs, contributing 20 lags of multiplicity one in each clock. For interval–interval, the ten simple–singular ordered band pairs add ten distinct lags each, also with multiplicity one.
* For zero base distance, in interval–interval the singular band's differences contribute ten matches at each of the five lags in H, and five matches in each of the two opposing cross-cosets of H. The opposing cosets are distinct since L is odd. At lag zero add the five simple self-pairs, giving 15. In each Paley-containing clock the only zero-base contribution is the five simple self-pairs.

Thus the large multiplicities come exactly from the two singular branches, not from repetitions of nonzero projective distances. The energy is a concrete analog of an overlap statistic: all off-band collisions are forbidden, while the unresolved final digit of each branch contributes a full cyclic order-five family.

## Replay at 125, 625, 3125

```js
for(const k of [3,4,5]){
 const Q=5**k,L=31*5**(k-1);
 for(const seed of [[81281,95481,190337],[82467,97335,193995],[83673,99225,197721]]){
  let [x,y,z]=seed.map(i=>i%Q),R=[];
  for(let t=0;t<L;t++){if(!x)R.push(t);[x,y,z]=[y,z,(x+y+z)%Q];}
  const C=new Map;
  for(const a of R)for(const b of R){const d=(b-a+L)%L;C.set(d,1+(C.get(d)||0));}
  let H={0:L-C.size};for(const c of C.values())H[c]=1+(H[c]||0);
  console.log(k,R.length,H,[...C.values()].reduce((a,b)=>a+b*b,0));
 }
}
```
