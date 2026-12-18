# Fourteen lower flips reach depth 118 by one exact launch

The [sharp depth-117 witness](https://github.com/eliottcassidy2000/math/blob/c734bd6a4c52d1e7af1fa16162bd4c8ee2244402/research/gilbreath-depth-117-sharp-fourteen-row-one-flips.md) can use one more [launch extension](https://github.com/eliottcassidy2000/math/blob/365dd0b7d3dac6209a3f982bfa4686ec8115a99d/research/gilbreath-four-pairs-depth-105-and-unrestricted-eight-veto-at-117.md). Prepend one minus sign, and keep the same fourteen flip exponents in absolute coordinates. This yields a positive depth-118 tape admissible at every prime. Prepending two instead hits every residue at 5, 7, and 13, so the same word cannot launch further. This is an explicit 118 upper bound on the flip count needed at that depth, not a lower bound there or a cutoff for the fourteen-flip family.

There is also a named translation check. In the coordinate of vals, where the second rightmost label is 0, the depth-118 tape has exactly one permissible translation residue modulo each of 3,5,7,11,13,17,19,23,29,31. Their unique joint class is **95716733152 mod 100280245065**; choose an odd representative to make the translated tape odd. This is the CRT residue of the translation, not the least prime in the tape or a claim that sufficiently many prime labels coexist. At depth 119 the launch consumes the last missing residue in three of these wheels at once.

## Exact replay

Use vals and ob from the [positive inverse recurrence](https://github.com/eliottcassidy2000/math/blob/c45f3453c5613bdaa756a417815394c4bf09c527/research/gilbreath-two-lower-inverse-flips-admissible-depth-72.md).

```js
const w="10000010000111101010010100110101011011010110110110101011010001001110011010110010000010011010101001101110110010000010",
 flips=[108,107,89,88,68,67,51,49,48,47,44,43,41,2];
const x=vals(118,"0"+w,flips);
if(x.length!==119||ob(x).length||ob(vals(119,"00"+w,flips)).join()!=="5,7,13")
 throw Error("launch");
let z=0n,M=1n;
for(const p of [3n,5n,7n,11n,13n,17n,19n,23n,29n,31n]){
 const allowed=[];
 for(let t=0n;t<p;t++)if(x.every(y=>(y+t)%p!==0n))allowed.push(t);
 if(allowed.length!==1)throw Error(p);
 while(z%p!==allowed[0])z+=M;
 M*=p;
}
if(z!==95716733152n||M!==100280245065n)throw Error("CRT");
```

This combines the exact marked launch with the same prime-packet distinction as the [local clock registry](https://github.com/eliottcassidy2000/math/blob/main/research/absolute-shtuka-common-puncture-bank-prime-packet-packing.md): knowing that each prime leaves a slot is weaker than retaining the single joint address at which all named slots agree.
