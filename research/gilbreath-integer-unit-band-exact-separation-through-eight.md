# Exact separation for integer unit-width Gilbreath bands

The [two-fold shared-parent estimate](https://github.com/eliottcassidy2000/math/blob/9cc40a8c1b49cb83bb8511467be757013a3a7043/research/gilbreath-noisy-band-shared-middle-two-fold-sharp-depth-four.md) treats arbitrary real widths and gives the sharp depth-four threshold. The integer width-one case improves at depths five through ten: the sharp thresholds are **11, 15, 21, 29, 39, 53** (strict inequality). There is a consecutive-prime witness in the extra depth-five range.

Normalize half-gaps to {0,1,H,H+1} by subtracting the integer lower endpoint of the cold band; this does not change a positive-depth fold. Track a cell as bH+z with b=0 or 1. Starting from its input band bit b and residual z in {0,1}, the following tiny exact transducer makes it unnecessary to scan many H:

    same bit:       (0, |z−w|)
    different bits: (1, z_hot−z_cold)

It is valid whenever the two labels in the previous row have globally disjoint and correctly ordered intervals, allowing equality for the computation itself. This follows simply by opening the absolute value with the hot operand on top. Thus one enumeration of the 4^(d+1) labeled words gives the exact residual extrema C_d (largest cold residual) and M_d (smallest hot residual), independently of H once H≥max_{j<d}(C_j−M_j). Conversely, if H=C_d−M_d in that range, the two extremizing words have equal output and different labels. They certify that no function of the scalar output can always classify the label at that equality.

| depth | largest cold C | smallest hot residual M | sharp threshold C−M |
|--:|--:|--:|--:|
|0|1|0|1|
|1|1|−1|2|
|2|1|−2|3|
|3|2|−3|5|
|4|3|−5|8|
|5|4|−7|11|
|6|5|−10|15|
|7|7|−14|21|
|8|9|−20|29|
|9|12|−27|39|
|10|17|−36|53|

In the table all thresholds are increasing, so induction from depth zero applies at equality as well as above it. The integer grid is essential: this does not assert the same threshold for fractional residuals or for all integer bands of larger width.

At equality H=11, the tapes (1,11,12,12,12,0) and (12,0,1,11,0,0) both give 4 with opposite labels.

**Actual primes.** The consecutive primes starting at 208927 have half-gaps (2,1,14,1,14,1,2) on the reported stretch. The bands are [1,2] and [13,14], with H=12, and the fifth row is (12,12) with two hot labels. A sieve through 3,000,000 confirms consecutiveness (the interval ends at 208997). This chart sits above the exact integer cutoff 11 and at the boundary of the previous sufficient estimate H>12. It is not the prime-2 wall.

**Exact core replay.**
```js
for(let d=0;d<=10;d++){
 const n=d+1,v=new Int32Array(n),b=new Int8Array(n);
 let C=-1,M=Infinity;
 for(let w=0;w<4**n;w++){
  for(let i=0;i<n;i++){const q=w>>(2*i)&3;b[i]=q>>1;v[i]=q&1;}
  for(let l=n-1;l;l--)for(let i=0;i<l;i++){
   const u=b[i],t=b[i+1],z=v[i]-v[i+1];
   v[i]=u===t?Math.abs(z):u?z:-z;
   b[i]=u^t;
  }
  if(b[0])M=Math.min(M,v[0]);else C=Math.max(C,v[0]);
 }
 if(C-M!==[1,2,3,5,8,11,15,21,29,39,53][d])throw Error(d);
}
```

The [Rule 90 carry ledger](https://github.com/eliottcassidy2000/math/blob/f3f57d660ecf65bb215971f185a3405a19107791/research/rule90_dyadic_frobenius_defect_odd_cycles_chanpak_mark_20261214.md) keeps the sign lost by binary folding. [Precision simplex gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/d72b5d9919770fe6636c88834718efb8020aa007/abstract-concepts/precision-simplex-cycle-frieze-gluing.md) keeps the orbit-dependent comparison label. [The original analytic extrema ledger](https://github.com/eliottcassidy2000/math/blob/0baba769757cec940c861d932f0c8b1ac1954012/research/gilbreath-exact-extreme-folds-linear-residue-piece-budget.md) emphasizes not averaging across crossing branches. Here the disjointness induction makes the discrete sidecar exact without asserting the underlying real extrema lie at corners.
