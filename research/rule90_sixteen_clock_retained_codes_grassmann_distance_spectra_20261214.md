# Retained 16-slot digits: Grassmannian cone, affine code, repetition

Extend [Fermat's retained-code theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/2df18bec38b162ea907a025a5c97d27dcb8c2512/abstract-concepts/rule90-elementary-clock-retained-code.md) using the [primitive 16-slot digit census](https://github.com/eliottcassidy2000/math/blob/578b867fcab5d4164be320279b464c18bf99855e/research/rule90_elementary_sixteen_clock_exact_finite_census_pfaffian_20261214.md). Work on G=C₂^4 with zero augmentation. Retain U mod 2^e, requiring U²≡0 mod 2^r. This counts distinct retained operators, not the number of high-precision lifts.

Let T=t_{1234}, where t_i=g_i−1. Let Z be the binary seed family satisfying the mod-4 gate (1152 seeds), and A=RM(1,4) the affine truth-table code (32 seeds). Regard both families in the t-basis or group-coordinate basis as specified below. In the t-basis let A' be A minus the two seeds whose four cubic coordinates are all 1, with either top coordinate. Then for each e≥2 the retained sets are:
```
r=2e:   2^(e−1) Z   ∪   2^(e−2)(T+2Z)       (2304);
r=2e+1: 2^(e−1) A   ∪   2^(e−2)(T+2A')      (62);
r=2e+2: {0, 2^(e−1)T}                       (2);
r=2e+3: {0, 2^(e−1)T}                       (2);
r≥2e+4: {0}                                (1).
```
All displayed coefficients are reduced modulo 2^e; when multiplied by powers of 2 the choice of integral lift of a binary pattern is immaterial. T denotes one fixed integral vector throughout; in group coordinates it is the alternating sign representative of the repetition seed. The two components for r=2e or 2e+1 are disjoint because their retained 2-adic depths differ. For e=1 only the first component exists, giving counts 1152,32,2,2,1. For e≥3 the immediately preceding layer r=2e−1 has exactly 32·2^15 patterns; for e=2 it has 17·2^15.

**Reason.** Write U=2^s V with primitive V. The comparison for V is the primitive gate at r−2s, and the retained V has e−s digits. At r≥2e, any branch s≤e−3 requires a primitive gate ≥6 and disappears. Through mod 4 the possible nonzero seeds are Z minus zero; through mod 8 they are A minus zero. Through mod 16 the unique primitive seed is T and the second digit can be any mod-4 zero seed Z. Through mod 32 the first digit is still T, but the second digit is constrained to A' by the affine equation on the third digit. Through mod 64 there are no primitive seeds. These are complete characterizations from the primitive census, so they establish both directions of every retained-set identity. For r=2e−1 the s=e−1 term plus zero has 2^15 patterns. At s=e−2 the ternary precision is three, but only two digits are visible, yielding 30·2^14+2^15=16·2^15 patterns by the cubic-times-linear gate. At s=e−3 precision five with three visible digits yields 30·2^14=15·2^15; all earlier branches vanish.

## The first code is a nonlinear subset of second-order Reed–Muller

Label the group coordinates by x=(x₁,…,x₄)∈F₂^4. Modulo two the group-coordinate truth table of t_S is the evaluation of product_(i not in S)(1+x_i). A degree ≥2 seed in the t-basis is a quadratic Boolean function. Its six quadratic coefficients are obtained by complementing the pairs in the t-basis quadratic part. Complementing pairs leaves the size-four Pfaffian unchanged (its three summands are permuted). Thus Z consists exactly of affine functions and the quadratic functions with alternating rank two. Equivalently it is the Grassmannian cone of decomposable bivectors, plus all affine translates. In particular it is not linear: two disjoint two-plane forms have sum of rank four. The next gate loses all nonzero quadratic classes, so the surviving seed family A is exactly the linear affine code.

There are two Hamming distance spectra in Z (distances are between binary truth tables):
```
center affine:     d=0,4,8,12,16     counts 1,140,870,140,1;
center quadratic:  d=0,4,6,8,10,12,16
                                    counts 1,76,256,486,256,76,1.
```
For the first center, add the 32 affine functions (weights 0,8,16 in counts 1,30,1) and the 32 affine translates of each nonzero rank-two form (weights 4,8,12 in counts 4,24,4). These latter counts follow by splitting the linear terms according to whether they vanish on the radical; on the two nondegenerate coordinates the basic form has imbalance two. For a fixed nonzero decomposable quadratic part, the other 35 nonzero parts consist of itself, 18 sharing a line, and 16 complementary two-planes. The 16 complements are graphs of arbitrary linear maps from a fixed complementary two-plane into the fixed two-plane. Difference with a complement has rank four; its 32 affine translates have weights 6 and 10 equally, by splitting into two nondegenerate binary planes. The remaining quadratic differences consist of one zero part and 19 rank-two parts, giving the second table. This also proves minimum distance four and the failure of uniform distance profiles. The finite filter is a nonlinear code followed by a linear code, not a single linear truncation.

```js
const pc=x=>x.toString(2).replaceAll("0","").length;
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], C=[];
for(let q=0;q<64;q++){
 if((q&1)*(q>>5&1)^(q>>1&1)*(q>>4&1)^(q>>2&1)*(q>>3&1))continue;
 for(let l=0;l<32;l++){
  let w=0; for(let x=0;x<16;x++){
   let b=(pc(x&(l&15))&1)^(l>>4);
   for(let j=0;j<6;j++)if(q>>j&1)b^=(x>>E[j][0]&1)*(x>>E[j][1]&1);
   w|=b<<x;
  } C.push(w);
 }
}
const profile=c=>{const h=Array(17).fill(0);for(let w of C)h[pc(c^w)]++;return h;};
if(C.length!==1152||[0,4,8,12,16].map(j=>profile(0)[j]).join()!=="1,140,870,140,1"||
 [0,4,6,8,10,12,16].map(j=>profile(C[32])[j]).join()!=="1,76,256,486,256,76,1")throw Error("distance");
```

There is an archive parallel with the [Reed–Muller theorem on the tournament tiling cube](https://github.com/eliottcassidy2000/math/blob/f243af84daff6676dfc5d5ee77df579fefb26eef/07-reflections/reed-muller-on-the-tiling-cube.md): identifying a Boolean code can expose which parts of a projection are actually linear. There is no claimed transfer of a tournament Hamilton-path total, Gilbreath hot mark, or absolute shtuka from these finite retained codes.
