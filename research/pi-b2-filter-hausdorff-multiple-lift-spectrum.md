# Exact Hausdorff spectrum of B2 filter multiplicity

2026-12-22. Extends [the all-period B2 kernel census](https://github.com/eliottcassidy2000/math/commit/f4f77d3a8dbde55af8e302bbe709290d6456c1ab), [the sharp diagonal six-clock](https://github.com/eliottcassidy2000/math/commit/9b93febcc2e903b8f0716c356c69be438cda078b), and [Hardy's grid-phase spectrum](https://github.com/eliottcassidy2000/math/commit/d630661bdf04da29b94cfdcebdcae93a3b004c04). For the filter, instead of a prescribed equally spaced grid, all lifts are joined by the exact root-period CRT kernel.

Write K for the 6/7 decimal Cantor set, delta=log_10 2 and
    F_(a,b)(x) = P_(a,b)(10)x mod 1.
The kernel theorem proves that two clean inputs share an image exactly when their binary difference is in the bounded integer root kernel. In particular their difference is periodic with period dividing the full lcm L=lcm(a,b,a+b,2a+b). This strong statement uses the eight-mark Weyl expansion: coefficient differences bounded by eight cannot produce a carry.

## 1. General support-to-dimension formula

On the 2^L labelled binary L-words use equivalence w~w' iff their difference is in the periodic root kernel. Let m_k be the fewest mixed coordinates among k distinct words from one equivalence class. If no such subset exists, no image has k lifts. Otherwise
    dim_H {z : #F_(a,b)^(-1)(z) >= k} = delta*(1-m_k/L).

Proof: the first L bits of any k inputs with the same image form k distinct equivalent words, because every pairwise difference is L-periodic. If any coordinate differs, every occurrence of it in all L-blocks is forced to those same binary values. If all words agree at a coordinate, allow a common fresh binary bit at every subsequent block independently. This realizes exactly the required periodic differences, with no further restriction from the kernel. Thus for each selected subset the set of source inputs is a copy of a deleted-digit Cantor set with dimension delta*(number of unmixed coordinates)/L. Finite union over selected subsets gives the maximum. Multiplication by the fixed integer P_(a,b)(10) modulo one is piecewise bi-Lipschitz on finitely many pieces, so it preserves this dimension for the image set. This proves the formula for the actual infinite fiber, not only periodic inputs.

## 2. Arbitrary B2: exact double-image dimension

For every a,b>=1, the least nonzero support fraction of a bounded {-1,0,1} kernel difference on the joint period is exactly 1/(2a+b).

After splitting g=gcd(a,b) lanes, use the CRT description of the normalized four root periods. A nonconstant univariate component of period n forces at least one nonzero site along the corresponding coordinate for EACH fixed choice of the others, since two different values cannot both be canceled by the same additive baseline. In independent CRT coordinates this costs fraction >=1/n. If the two even periods share parity, a nonconstant even component on even just one parity sheet costs >=1/(2*(n/2))=1/n of the full normalized joint period; an odd component costs >=1/n across both sheets. A function constant on every independent coordinate but depending on parity costs at least 1/2. An everywhere constant nonzero component costs the whole lane. Therefore any nonzero signed kernel word on one normalized lane has support at least 1/max(a/g,b/g,(a+b)/g,(2a+b)/g). Returning to the full period can reduce this by at most the lane factor 1/g. Conversely the indicator of one residue modulo 2a+b is a binary kernel word, so the lower bound is attained as a difference of two binary words.

Hence
    dim_H {z : #F_(a,b)^(-1)(z) >=2}
      = (1-1/(2a+b))*log_10 2.
This holds whether the CRT root clocks are independent or share parity. It gives a literal geometric measure of the marked-root period, not a mere analogy to dimension.

## 3. Diagonal B2: full multiplicity spectrum at all h

Take a=b=h. On each lane the L=6h periodic words are controlled by the six-bit primitive-frequency register. There are 19 classes with sizes 1,2,6,10 of multiplicities 6,6,6,1. For a subset from one class, let s be the number of mixed bit positions. The maximum available subset size at budget <=s is exactly
    s:    0 1 2 3 4 5  6
    c(s): 1 1 2 2 4 5 10.
Equivalently the minimum mixed sites for k=1,...,10 are [0,2,4,4,5,6,6,6,6,6]. The finite exact proof enumerates 64 six-bit words, groups by the two differences of paired parity contributions, then checks every nonempty subset of each group (at most 1023 in the largest group). A subset's mixed mask is OR xor AND of its words.

A replay:
```js
const groups=new Map(),c=Array(7).fill(0);
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
for(let w=0;w<64;w++){
 let x=Array.from({length:6},(_,i)=>(w>>i)&1);
 let d=[x[0]-x[3],x[4]-x[1],x[2]-x[5]];
 let key=[d[0]-d[1],d[0]-d[2]].join(",");
 if(!groups.has(key))groups.set(key,[]);groups.get(key).push(w);
}
for(let f of groups.values())for(let s=1;s<2**f.length;s++){
 let a=63,b=0;
 for(let j=0;j<f.length;j++)if(s>>j&1){a&=f[j];b|=f[j]}
 let m=pc(a^b);for(let r=m;r<=6;r++)c[r]=Math.max(c[r],pc(s));
}
if(c.join()!=="1,1,2,2,4,5,10")throw Error("support");
```

At h independent lanes the exact maximum number of lifts available under a total mixed-position budget S (0<=S<=6h) is
    C_h(S)=10^floor(S/6) * c(S mod 6).
Indeed any selected group of k words projects to subsets in the individual lane fibers, and its size is at most the product of those projection sizes. Conversely a Cartesian product achieves that product with exactly the union of the mixed positions. Thus the capacity problem is deterministic integer allocation. The only nontrivial partial budget choices are 2,4,5, with capacities 2,4,5. Two such partial lanes can always be consolidated without decreasing capacity: 2+2 ->4; 2+4 ->6; 2+5 ->6; 4+4 ->6+2; 4+5 ->6+2; 5+5 ->6+4. This leaves at most one partial lane. Monotonicity of the displayed C_h handles unused budget, and full lanes plus a residual realize it.

Therefore for every 1<=k<=10^h, define S_k=min{S:C_h(S)>=k}. The exact Hausdorff spectrum of F_(h,h) image multiplicity >=k is
    (1-S_k/(6h))*log_10 2.
For h=1 the dimensions for k=1..10 are delta, 2delta/3, delta/3, delta/3, delta/6, then five zeros. For h>1, the dimension ladder is obtained by this base-ten capacity with residues c; the ten is the actual maximal lane fiber, not the external decimal-base convention.

## 4. Exact phase counts beyond the zero-dimensional threshold

If k>5*10^(h-1), the dimension is zero and EVERY source lift is 6h-periodic, because the budget must be all 6h positions. For all periodic input images the number of distinct phases with size 2^i 3^j 5^l is the coefficient of X^i Y^j Z^l in
    (6+6X+6XY+XZ)^h.
Indeed the independent periodic lane fibers have size distribution {1:6,2:6,6:6,10:1}, and any nonperiodic lift of a periodic input is impossible since their difference is periodic. Consequently the exact finite number of images with at least k lifts above the zero-dimensional threshold is the sum of those coefficients whose size meets k. At k=10^h there is exactly one phase, zero. At h=1, k=6 there are seven phases, and at h=1,k=7 there is one.

## Historical mechanisms read

* [March staircase diagonal and dimension census](https://github.com/eliottcassidy2000/math/commit/41713632a3fb94cdbacbe04ed3bb3881b4af9a09): the actual geometric dimension must be derived rather than identified with a suggestive square-root ratio.
* [May Lucas/Wythoff/Zeckendorf geometry](https://github.com/eliottcassidy2000/math/commit/e992a76d60dac6308eecc55ff4983922f50751b4): two recursive arrivals retain a common coordinate constraint rather than treating the entire Boolean cube as free.
* [March metagraph association-scheme failure](https://github.com/eliottcassidy2000/math/commit/b6272e4db9a7d668d9917aba21c2613313b7f22b): an orbit-count marginal is not multiplicatively composable; here we prove independence of the named lanes explicitly before multiplying support capacities.

These exact fractal spectra measure ambiguity in the filter, not the location of any hypothetical late pi tail.
