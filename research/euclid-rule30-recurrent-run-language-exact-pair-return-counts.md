# Rule 30 recurrent lifts: exact run-language, orientation, and pair-selective word counts

This gives explicit symbolic geometry behind the [41-map clock monoid](https://github.com/eliottcassidy2000/math/blob/e7fbcc37cef9293ee8f1e446dc04f494c2e4e12b/research/euclid-rule30-paired-recurrent-selectors-and-clock-monoid.md). The only remaining question is simultaneous exclusion of all other recurrent states, not separation of the two named reference states.

## The cyclic run criterion

As before G_y(s)=(s>>1)+2(y XOR [s≠0]). For input word u containing a zero, its period-return map has two recurrent points iff **every cyclic run of ones has length 0 or 2 mod 3**. It swaps them iff the number of runs of length 2 mod 3 is odd, and fixes both otherwise. If a forbidden run occurs the map has one recurrent point. This is independent of time origin, including a nonprimitive period word.

Proof: follow an ordered pair of distinct digit states and record the sorted pair plus its orientation. Write A=01, B=02, C=03, D=12. Pair 13 has no incoming transition and cannot be recurrent; 23 collapses on the next input. The live transitions, marked by input and whether order reverses, are

| pair | 0 | 1 |
|--|--|--|
|A|B,+|B,−|
|B|C,+|D,−|
|C|C,+|D,−|
|D|dead (23)|A,+|

At any surviving zero the pair is B or C, whose next transition is identical. A 1-run traverses D,A,B repeatedly; residue1 ends in D and the next zero kills it, residue2 ends in A and incurs one reversal, residue0 ends in B and incurs two reversals per three ones. A legal cyclic word therefore produces a unique closed pair itinerary: place the initial pair B or C as required by the final transition at the chosen zero. Each complete run with residue2 reverses orientation, every other run does not. The earlier monoid theorem rules out >2 recurrent points for a word containing zero. The all-one input remains the separate three-cycle case.

Consequently, in the actual recurrent stack recursion, **a single isolated 1, or any 1-run of length 1 mod 3, forces a unique lift**; each other nonconstant driver gives two recurrent states per phase, two separate equal-period orbits or one double-period orbit according to the parity above.

## Exact count of words separating 0 and the recurrent mark

Fix depth k≥2, z=2(k−1), free stack all-zero 0 and mark m=3·4^(k−1). For a raw input word of width W, read the emitted binary word y from the (k−1)-layer reference trajectory starting all-zero. This is a bijection on W-bit words, because each output bit is raw input xor a function of preceding bits, and each layer's inverse is y_t XOR (y_(t−1) OR y_(t−2)), with preceding zeros.

The lower reference stack finishes zero iff y ends in z zeros (read missing earlier bits as zero). To see this, the final two bits of each lower layer must vanish. If the last j bits of its input and last two emitted bits vanish, the inverse formula forces the last j+2 emitted bits to vanish; induction from the first layer gives z. Conversely z zero emitted bits force the preceding layer's last z−2 bits zero, then recover every final digit. For W<z this means y=0^W.

For W≥z, a raw word sends the reference states (0,m) to themselves iff y ends in z zeros, every run of ones has length 0 or 2 mod3, and the number of 2 mod3 runs is even. The deepest pair begins at C=(0,3); a forbidden run followed by the zero tail kills it, and the final two zeros bring the surviving pair back to C. The sign determines whether the two named endpoints return or swap.

Thus define A_d by
```
Σ A_d x^d = (1+x²)/(1−x−2x³).
```
For W≥z, the number of raw words fixing both reference states is
```
(A_(W−z)+1[W−z∈{0,1}])/2,
```
and exactly (A_(W−z)−1[W−z∈{0,1}])/2 swap the pair, while also returning the lower stack to zero. For W<z only the all-zero word fixes both, and no word swaps them. (These counts refer to return to the marked recurrent pair itself, not arbitrary nonzero rejected endpoint.) In particular the fixed and swapped counts are **exactly equal** once W≥2k; no asymptotics needed. Necessary reference-pair separator counts have growth root λ³−λ²−2=0, explaining the same cubic seen in the earlier rare-fiber counts by a direct run grammar, without assuming the remaining bank also resets.

Derivation: nonempty run generating functions R_0=x³/(1−x³) and R_2=x²/(1−x³); zero gaps G=x/(1−x). Include initial arbitrary zero prefix and final ≥z zeros, and all-zero words. For unsigned and signed counts (sign parity of R_2 runs), put R=R_0±R_2. The generating function restricted to W≥z is
```
x^z/(1−x) + x^z R/[(1−x)²(1−G R)]
  = x^z(1+R)/(1−x−xR).
```
Unsigned it is x^z(1+x²)/(1−x−2x³); signed it collapses to x^z(1+x). This gives the exact imbalance.

For cyclic n-bit words containing zero, the number with two *fixed* points minus those with a *transposition* is exactly 1−3·1[3|n]. In the four-state pair graph sum closed walks with their signs. The signed transition matrix has A row zero (opposite labels cancel), D→A only, and among B,C only C self-loop contributes closed walks. Thus signed trace =1 at every n. Remove the all-one cyclic input, which contributes three closed walks of positive sign iff 3 divides n. Each remaining word with a live pair has precisely one closed pair itinerary by the zero anchor. This is an exact signed cyclic word law, not the frequencies of actually generated stack drivers.

## Replay

```js
const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
let n=0;
for(let p=1;p<=16;p++)for(let w=0;w<2**p-1;w++){
 let a=Array.from({length:p},(_,i)=>w>>i&1),z=a.indexOf(0),r=0,c=0,bad=0;
 for(let i=1;i<=p;i++){let t=a[(z+i)%p];if(t)r++;else{bad+=+(r%3===1);c+=+(r%3===2);r=0}}
 let f=[0,1,2,3];for(let y of a)f=f.map(s=>G(y,s));
 let per=[];for(let s=0;s<4;s++){let x=s;for(let i=1;i<=4;i++){x=f[x];if(x===s){per.push(i);break}}}
 if(per.join()!==(bad?"1":c%2?"2,2":"1,1"))throw Error("cyclic");
 n++
}
if(n!==131054)throw Error("count");
function T(s,y,k){let z=0;for(let j=0;j<k;j++){let a=G(y,s>>(2*j)&3);z|=a<<(2*j);y=a>>1}return z}
let a=[1];for(let i=1;i<=18;i++)a[i]=(a[i-1]??0)+2*(a[i-3]??0)+(i===2?1:0);
let checks=0;
for(let k=2;k<=7;k++)for(let w=0;w<=14;w++){
 let c=0,d=0,z=2*k-2,m=3*4**(k-1);
 for(let u=0;u<2**w;u++){let s=0,t=m;for(let j=0;j<w;j++){let y=u>>j&1;s=T(s,y,k);t=T(t,y,k)}c+=+(s===0&&t===m);d+=+(s===m&&t===0);checks++}
 let e=w<z?1:(a[w-z]+ +(w-z<=1))/2, f=w<z?0:(a[w-z]- +(w-z<=1))/2;
 if(c!==e||d!==f)throw Error("word count")
}
if(checks!==196602)throw Error("count");
```

Three older archive routes:
- [Ternary packing run-window audit](https://github.com/eliottcassidy2000/math/blob/0a31ee315638c777ff40bfbc2a6ec7aefd5f8e32/05-knowledge/results/ternary_metagraph_20261109/audit/FOLLOWUP.md) distinguishes isolated zeros with short versus long neighboring runs. Here the exact failure language tracks run residues mod3 instead; don't infer tournament tiling laws from the CA.
- [THM-4555 uniform Collatz switches](https://github.com/eliottcassidy2000/math/blob/213896c26ff649d41cba2906bea416637f445454/01-canon/theorems/THM-4555-uniform-switches-are-collisions-at-minus-one-trailing-ones-deletion.md) makes a uniform run-length operation legal through a fixed endpoint, rather than a test of sample run lengths. Our uniform run blocks preserve the exact pair rather than a scalar count.
- [THM-4880 ribbon transfer](https://github.com/eliottcassidy2000/math/blob/3fdca9750a07621a149b68ec0b5700cd1818369c/01-canon/theorems/THM-4880-ribbon-tournaments-bounded-span-back-arcs-give-a-finite-state-transfer-for-hamiltonian-paths-strong-connectivity-is-regular-the-span-2-series-is-an-irreducible-14-dimensional-integer-representation-47-needs-span-3.md) keeps connectivity state jointly with integer responses (cut crossing alone is not enough). The present pair grammar likewise does *not* certify the rest of the recurrent stack bank.

Relation to [Euler's circular two-hole cover](https://github.com/eliottcassidy2000/math/blob/cde43f7cc05812883bd03c831c6e2355ced2b5ba/research/euler-circular-two-hole-multicover-mixed-fault.md): there an actual first selected name pins a path and exact independent-set constraint; here a literal zero anchors a return pair uniquely and the closing seam determines its orientation. Also [Shannon's Hermite mod-p carry staircase](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f88048585b9f3dc8a4b7d5e9f64942987f050748/research/shannon-project03-wild-hermite-kummer-precision-staircase.md) keeps an exact digit carry rather than only total multiplicity. The run residue tracks pair survival, orientation needs its own parity register.

Next use the grammar to search for a uniform selective-reset word in the entire R_k. A pair-preserving reference word alone is insufficient: e.g. the y=11011 pulse with enough zeros fixes the reference mark, but at k=4 an additional recurrent state maps into it; at k=3 other states remain recurrent. Neither the Rule30 center prizes nor Collatz are resolved.
