# Width seven hides the smallest possible apex change from three moments

The [width-seven strict collision](https://github.com/eliottcassidy2000/math/blob/a458fae534b3b2b32998e796f7b9ef69b1b34f49/research/riemann-gilbreath-width-seven-unit-apex-three-moment-collision.md) shows that a fourth moment is needed for exact magnitude. The positive difference of the two apices, however, cannot be one: the first moment fixes parity. The sharp nonzero difference is **two**, even if one apex is exactly one and every comparison sign is strict. There is also an exact all-width classification for whether the first moment and pins determine the parity.

## Sharp width-seven family

For integers M≥1 and 1≤t≤M, set the cumulative half-offsets to

    A = (0,125M,225M,228M,251M,259M,303M,487M+t)
    B = (0,125M,223M,231M,249M,260M,303M,487M+t).

The unscaled free quartets are translates of (2,5,28,36) and (0,8,26,37), shifted by 223. The latter two quartets share power sums **71, 2109, 68741** in degrees 1, 2, 3 (check below). Hence the initial offset, first and last gaps, total span and first three offset moments all agree. Take adjacent differences right minus left, then take their absolute values.

| subtraction row | A | B |
|---|---|---|
| 1 | −25M,−97M,20M,−15M,36M,140M+t | −27M,−90M,10M,−7M,32M,141M+t |
| 2 | 72M,−77M,−5M,21M,104M+t | 63M,−80M,−3M,25M,109M+t |
| 3 | 5M,−72M,16M,83M+t | 17M,−77M,22M,84M+t |
| 4 | 67M,−56M,67M+t | 60M,−55M,62M+t |
| 5 | −11M,11M+t | −5M,7M+t |
| 6 | t | 2M+t |

This gives a common strict tape and equality of all ordered offset residues for any finite odd wheel dividing M. At M=t=1 the common span is 488 and the apices are 1 and 3; no smaller positive separation can occur. This sharpness concerns the *apex difference*, not the span. Taking M divisible by the wheel and all small odd primes gives the arbitrarily prescribed wheel witnesses, with separation 2M, not necessarily the smallest possible separation on that wheel. Double the offsets for odd prime sites. The standard joint admissibility and composite-site CRT argument applies: small odd primes ≤16 see only residues 0 and 2t, and large primes see at most 16 marks. Any claim of consecutive-prime realization remains conditional on Dickson.

## Exactly when a first moment reads the parity

Let w≥4 be the number of gaps. The free cumulative indices are J={2,3,…,w−2}; the remaining offsets are pinned (including zero). Modulo two the apex is the w-th difference of the cumulative tape, hence its coefficient at i is the parity of binom(w,i), irrespective of every comparison sign. By Lucas it is 1 exactly on the binary submasks of w.

The first cumulative-offset moment and pins determine parity **iff** this indicator is constant on J:
* It is all zero if w is a power of two or one greater than a power of two; the pins already suffice.
* It is all one if w is one less than a power of two; now the first moment supplies the free sum.

To check there are no other cases, write w=2^h+r. If r≥2 the index 2^h is free and present. If w is not all ones, some lower bit is missing, and its singleton index belongs to J unless it is bit zero. In the latter case the free index 3 is absent. When r=0 or 1 only the endpoint indices and possibly the next-to-end indices are present, as asserted.

For necessity, choose a strictly increasing integer offset list in any open chamber where no compared difference is zero. Such lists exist: use gaps 1,3,9,…, whose adjacent absolute-difference rows are positive geometric lists with all comparisons strict. Choose free indices i and j with opposite indicators. Scale all offsets by an arbitrarily large multiple of the odd wheel product, then add that odd product at i and subtract it at j. Order, pins, and the entire strict comparison tape persist for large scale by continuity, the first moment stays exactly fixed, and every ordered wheel residue is unchanged. The apex parity changes. Thus neither the full tape nor a finite odd wheel repairs the missing first-moment parity at the other widths. This last argument does not preserve the second or third moments.

## Exact replay

```js
const p=[2,5,28,36],q=[0,8,26,37];
for(let k=1;k<=3;k++)if(p.reduce((s,x)=>s+x**k,0)!==q.reduce((s,x)=>s+x**k,0))throw Error("moment");
const mask=x=>{let y=x.slice(1).map((v,i)=>v-x[i]),s=[];while(y.length>1){let a=y.slice(1).map((v,i)=>v-y[i]);s.push(...a.map(Math.sign));y=a.map(Math.abs);}return [y[0],s.join()];};
for(let M=1;M<=100;M++)for(let t=1;t<=M;t++){
const a=mask([0,125*M,225*M,228*M,251*M,259*M,303*M,487*M+t]),b=mask([0,125*M,223*M,231*M,249*M,260*M,303*M,487*M+t]);
if(a[0]!==t||b[0]!==2*M+t||a[1]!==b[1]||a[1].split(',').includes('0'))throw Error([M,t]);
}
for(let w=4;w<=2048;w++){
let v=new Set;for(let i=2;i<=w-2;i++)v.add((i&w)===i);
const is2=n=>n>0&&(n&(n-1))===0;
if((v.size===1)!==(is2(w)||is2(w-1)||is2(w+1)))throw Error(w);
}
```
