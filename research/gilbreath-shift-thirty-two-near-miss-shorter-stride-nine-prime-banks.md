# A larger cap can give a much shorter nine-prime stride

For the 23 disjoint target addresses from the two shift-30 near misses, [the cap frontier](https://github.com/eliottcassidy2000/math/blob/f2eda3ed6ee7fcfeadccd029c82f283ee949f165/research/gilbreath-shift-thirty-both-near-miss-nine-prime-bank.md) proves nine primes necessary, and first attainable at cap 73 or 103. But forcing the smallest cap is not the same as minimizing the progression stride. The following nine-prime banks, both of cap 131, give smaller odd products:

| Protected marks | Odd product | Factor reduction versus the displayed earliest-cap witness |
|---:|---:|---:|
|11|1,931,069,481,055|20.84×|
|12|19,158,209,632,991|4.44×|

Each listed pair (p,r) imposes start ≡ −2r mod p. Odd parity doubles the shown progression strides. The larger cap is useful precisely because it permits smaller primes elsewhere; neither product is asserted to be the global least. Wider physical-wheel scores and actual prime realization remain additional tests.

```js
const E=[0,30,62,99,137,167,215,245,275,305,335,365],H=[32,95,161,191,236,242,285,294,312,324,8,20,42,60,75,140,144,152,168,233,272,282,300];
const R=[[11,1931069481055,[[31,2],[13,12],[131,32],[71,69],[11,9],[17,8],[5,1],[19,3],[29,10]]],[12,19158209632991,[[131,32],[47,3],[19,8],[13,12],[11,9],[17,10],[101,60],[29,10],[23,2]]]];
for(const [n,promised,A] of R){
 if(A.length!==9||new Set(A.map(x=>x[0])).size!==9)throw Error("bank size");
 if(A.some(([p,r])=>E.slice(0,n).some(e=>e%p===r)))throw Error("endpoint collision");
 if(H.some(h=>!A.some(([p,r])=>h%p===r)))throw Error("uncovered target");
 if(A.reduce((s,[p])=>s*BigInt(p),1n)!==BigInt(promised))throw Error("stride");
}
```
