# Eleven unindexed witnesses really are necessary to reject the expensive rank assignment

In [the width-61 repair](https://github.com/eliottcassidy2000/math/blob/d79ee6652f6f4d2bc2f1a3a30c9718a83372b9e2/research/gauss-gilbreath-peak-unindexed-prime-bank-width61.md), eleven named prime values were irredundant within the displayed bank. Optimize over **every possible unindexed prime witness in the original window** to reject the specific assignment 14,957,573 at rank 968,185. The exact minimum is still 11. This does not prove that every width-61 certificate needs eleven, or that a width reduction requires excluding the assignment in other computational models.

The two-anchor earliest/latest envelope forces ranks 968183 and 968209, with values 14957519 and 14958133. Any assignment inside this block may be combined with the actual prime tape outside. Hence outside witnesses cannot help to exclude it. The following 25 candidates are all actual interior primes (can be checked by trial division):
```
14957573 14957633 14957653 14957681 14957729 14957737 14957771 14957809 14957821 14957849 14957863 14957893 14957897 14957947 14958017 14958019 14958029 14958037 14958043 14958049 14958059 14958061 14958103 14958107 14958127
```

In the wheel path graph between these forced ranks, fix the disputed rank to 14957573. Tag each path with the subset of the 25 primes it contains. In a fixed candidate vertex at a fixed rank, erase occurrence masks strictly contained in another: every continuation of the smaller mask can also be appended to the larger mask. Starting from the left endpoint, carry these antichains forward along all increasing candidate edges respecting the indexed mod-4 word and the fixed rank. At the right endpoint take complements. There are 146 minimal missing-prime masks. Excluding all offending paths is exactly hitting all of these masks.

Five singleton masks force 14957633, 14957653, 14957681, 14957729 and 14957737 in every bank. The independent exact recursion below shows no five extra witnesses hit the remaining masks; the six other values in the listed witness attain the bound. Masks are bit-indexed by the 25-prime list above. The arithmetic replay uses the candidate construction from the width-61 note; for each rank it selects the named ending and loops over the earliest/latest range, appending all candidates larger than its old vertex. It stores only inclusion-maximal presence masks at each new vertex.

```js
const missing=[32,16,8,4,2,832,704,448,168448,168192,168064,166400,166144,166016,102912,102656,102528,100864,100608,100480,53760,53504,53376,51712,51456,51328,29184,28928,28800,27136,26880,26752,14848,14592,14464,7680,7424,7296,5888,5760,5504,5440,5312,3840,3712,3456,3392,3264,1920,27918336,27852800,23724032,23658496,20578304,20512768,19791872,19726336,19333120,19103744,19054592,19030016,19017728,19015680,18989056,18964480,18952192,18950144,15335424,15269888,12189696,12124160,11403264,11337728,10944512,10715136,10665984,10641408,10629120,10627072,10600448,10575872,10563584,10561536,7995392,7929856,7208960,7143424,6750208,6520832,6471680,6447104,6434816,6432768,6406144,6381568,6369280,6367232,4063232,3997696,3604480,3375104,3325952,3301376,3289088,3287040,3260416,3235840,3223552,3221504,2031616,1802240,1753088,1728512,1716224,1714176,1687552,1662976,1650688,1648640,1015808,966656,942080,929792,927744,901120,876544,864256,862208,507904,483328,471040,468992,253952,241664,239616,192512,190464,178176,171008,126976,124928,112640,105472,63488,56320,31744];
const primes=[14957573,14957633,14957653,14957681,14957729,14957737,14957771,14957809,14957821,14957849,14957863,14957893,14957897,14957947,14958017,14958019,14958029,14958037,14958043,14958049,14958059,14958061,14958103,14958107,14958127];
const witness=[14957633,14957653,14957681,14957729,14957737,14957771,14957849,14957893,14957897,14958029,14958037];
const mask=witness.reduce((s,p)=>s|(1<<primes.indexOf(p)),0);
if(!missing.every(m=>m&mask))throw Error("bad upper bound");
const forced=missing.reduce((s,m)=>((m&(m-1))===0?s|m:s),0);
const rest=missing.filter(m=>!(m&forced));
function hits(S,k){
 if(!S.length)return true;
 if(!k)return false;
 for(let q=S[0];q;q&=q-1) {
   const b=q&-q;
   if(hits(S.filter(m=>!(m&b)),k-1))return true;
 }
 return false;
}
if(hits(rest,5))throw Error("would beat 11");
```

There are distinct optimal banks: the witness in the linked note and the one here differ in two entries. No additional ranked observation or compositeness proof is used.
