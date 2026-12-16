# A late Collatz leading-trit word is mechanical up to separated adjacent swaps

Conditional only on nonrepetition of a positive-magnitude orbit on either signed shortcut rail. Starting from the [exact leading-trit identity](https://github.com/eliottcassidy2000/math/blob/83a72805196d7d56b448e9014d04270c1a5ed882/research/collatz-leading-ternary-trit-exact-balanced-count.md), there is one fixed mechanical comparison word in the ternary leading-trit observable. The actual word differs from it, sufficiently late, by disjoint adjacent swaps with separation tending to infinity. On the + rail the swaps are all 01→10; on the − rail all are 10→01. Here bit 1 denotes leading ternary digit 1; bit 0 denotes leading digit 2.

For every fixed K, the recurrent length-K trit language is exactly the K+1 words of the irrational rotation by log₃2. This does not show that a nonrepeating Collatz orbit exists, or that the swaps eventually stop.

## The exponent comparison makes the swap exact

Write α=log₃2, a_j for the odd-prefix count, and P_j=2^j n_j/3^a_j for the signed normalized height. By the [summable carry limit](https://github.com/eliottcassidy2000/math/blob/d8a44dddb4fb657a3fb23226c93aec4a016515a4/research/collatz-signed-return-bohr-test-and-ternary-mantissa.md), P_j tends to a finite L>0 and the errors e_j=log₃(P_j/L) approach zero monotonically from below on the + rail and from above on the − rail.

Put z_j=log₃ L−jα, and let D_j=floor(z_j+e_j)−floor(z_j). The actual integer ternary exponent is a_j+floor(z_j)+D_j. Since the leading-trit bit is the odd-step bit minus the change in that exponent (the exact finite identity in the source), it follows that
```
b_j = w_j + D_j − D_(j+1),
w_j = floor(z_j) − floor(z_(j+1)).
```
The odd-step bit cancels completely. Once |e_j|<1, the only possible nonzero value of D_j is −1 on the + rail and +1 on the − rail. Nonzero D_j means the exact rotation phase falls in a shrinking interval of width |e_j| next to a fixed cut, on a fixed side.

For fixed K, if the remaining |e_t| is below min_(1≤k≤K) ||kα||, two nonzero D marks cannot occur within K positions after t. Otherwise two unperturbed phases in the same one-sided interval of width |e_t| would have circular separation below that minimum. As e_t tends to zero this holds for every K eventually. An isolated D_j changes just the two bits (j−1,j), with opposite changes. The fact both bits are binary forces exactly the oriented swap stated above. The resulting comparison is not a claim that distinct signed orbits share the same phase L.

## Exact finite language and one-sided horizons

For a window of length k, the original telescoping identity says its leading-trit count differs from kα by a fractional endpoint difference minus the signed increment in log₃P. Since that increment lies between zero and |e_t| with the rail's sign, the count is floor(kα) or ceil(kα) whenever
```
+ rail: |e_t| < min_(1≤k≤K) {kα};
− rail: |e_t| < min_(1≤k≤K) (1−{kα}).
```
Apply this to every subwindow of a proposed length-K word. If S_i counts its first i ones, any two values S_i−iα differ by strictly less than one. There is therefore a phase ϕ for which S_i=floor(iα+ϕ) for every prefix (take ϕ between their maximum and one plus their minimum). Thus the word is a mechanical factor. As the phase varies, the K distinct cuts at the nonzero −iα create K+1 different prefix-count vectors. Each interior phase cylinder occurs for infinitely many orbit starts by density of the irrational rotation and e_j→0, so every factor is recurrent and no extra factor is. The exact arithmetic replay checks the K+1 count through K=128; at K=128 the two one-sided limiting lags are 65 and 84. A sufficient + tail bound is 1/100, and a sufficient − tail bound is 1/600.

This strengthens the count on **one** orbit rather than deleting candidate parity words across seeds. In fact [Riemann's finite joint construction](https://github.com/eliottcassidy2000/math/blob/64ec0a4046cfdb1cacc29b6c595bf8c4c91783f0/research/collatz-all-parity-words-share-one-exact-ternary-digit-block.md) shows any boundary-free mechanical trit block is compatible with every parity word in suitably translated finite seeds. Thus adding the trit block in that uniform setting does not thin the finite parity sieve. The separated-swap law is a constraint on a single stabilized phase and its chronological exceptions.

The [Fermat/Bott clock atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/README.md) suggested retaining the signed integer lift around the cut. The [Farey address dictionary](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/01-canon/theorems/THM-4714-collatz-parity-numbers-are-mandelbrot-external-angles-and-minkowski-farey-addresses.md) suggested comparing a mechanical coding with the correct observable rather than identifying it with parity; [the Farey packing gauge](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/05-knowledge/results/affine_smith_farey_ceiling_exact_logarithmic_packing_measure_20261210.md) suggested isolating the near-cut visits; and [the two staircase comparison](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/05-knowledge/results/collatz_zero_padded_address_and_two_staircase_comparison_20261209.md) supplied the warning that one correct coding does not automatically determine the eventual input address.

```js
function cmpPow(a,b){let x=1n,y=1n;if(a>=0)x*=2n**BigInt(a);else y*=2n**BigInt(-a);if(b>=0)y*=3n**BigInt(b);else x*=3n**BigInt(-b);return x>y?1:x<y?-1:0;}
function floor3(k){let b=0;while(cmpPow(k,b+1)>=0)b++;return b;}
function language(K){
 const p=Array.from({length:K+1},(_,i)=>floor3(i));
 const cuts=p.slice(1).map((v,i)=>[i+1,v]).sort(([i,a],[j,b])=>-cmpPow(i-j,a-b));
 const v=p.slice(), W=new Set(), put=()=>W.add(v.slice(1).map((x,i)=>x-v[i]).join(""));
 put();for(const [j] of cuts){v[j]++;put();}
 if(W.size!==K+1)throw Error("language size");
 const hi=cuts[0],lo=cuts.at(-1);
 return {lo,hi};
}
for(let K=1;K<=128;K++)language(K);
const {lo,hi}=language(128);
if(lo[0]!==65||hi[0]!==84)throw Error("one-sided gaps");
if(cmpPow(100*lo[0],100*lo[1]+1)<=0||cmpPow(600*hi[0],600*(hi[1]+1)-1)>=0)throw Error("rational lower");
```
