# Four distinct addresses suffice through 24 mask bits; exact fault feasibility at every width

The [three-read adaptive distinct-address result](https://github.com/eliottcassidy2000/math/blob/eaa9bc94042869e818ac8ec9045962560252e016/research/gilbreath-mask-adaptive-three-reads-with-distinct-addresses.md) stops at seven bits. The [16-bit four-read bank](https://github.com/eliottcassidy2000/math/blob/08526b7dec30c8283387445bbba68875aae7f08d/research/littlewood-gilbreath-mask-width-eight-sixteen-three-read-break.md) permits guards by row. Here a single pattern of four *distinct* full-guard addresses works at every width from 8 through 24, and four is optimal even with feedback in this range.

Use the same prepared ratio model with M bits, 0≤s<4M, and factor max(1,s+1−4j) at site j=0,…,M−1. Choose the last four addresses 4M−4 through 4M−1 with every site in the guard, and common modulus Q=67,108,859. Order the sites by increasing factor in a row. The four sequences are then 4j+1, 4j+2, 4j+3, 4j+4 for j=0,…,M−1. At M=24 each of the six address-pair projections is injective on all 16,777,216 masks. The same projections at all smaller widths are restrictions to the masks supported on the lowest factor indices. Thus one wrong answer is correctable: two distinct masks can agree on at most one of the four reports. The prior three-read lower results supply optimality, including the distinct-address failure at eight. The modulus here is an explicit witness, not claimed minimal, and 24 is not an upper cutoff.

## Exact replay at width 24

For each address pair the integer r0 Q+r1 encodes its ordered residues injectively. Q²<2^52, and all the modular multiplications below have integer intermediates below 2^33; Float64Array stores these integers exactly. To obtain r0 by flooring the quotient, note that the distance of a nonintegral quotient from the nearest integer is at least 1/Q>2^−26 and half the largest binary64 spacing below Q is ≤2^−28.

```js
function test(k,p){const n=2**k,A=new Float64Array(n),out=[];for(let a=0;a<4;a++)for(let b=a+1;b<4;b++){A[0]=p+1;for(let x=1;x<n;x++){const bit=x&-x,j=31-Math.clz32(bit),v=A[x^bit],L=Math.floor(v/p),R=v-L*p;A[x]=(L*(Math.max(1,4*j+a+1))%p)*p+(R*(Math.max(1,4*j+b+1))%p);}A.sort();let c=0;for(let x=1;x<n;x++)if(A[x]===A[x-1])c++;out.push(c);}return out;}
const result=test(24,67108859);
if(result.some(Boolean))throw Error(result);
console.log(result); // [0,0,0,0,0,0]
```

## Exact feasibility for any number of distinct addresses

At any width M≥1, fix an integer modulus q≥2 and let D=2t+e+1 for t wrong answers and e marked erasures. With the restriction that no address recur on a branch, recovery is possible iff
```
D ≤ #{f∈{2,3,4}: f is not 1 modulo q}
  = 2 for q=2 or 3, and 3 for q≥4.
```
The upper bound is a fixed bank: for bit j use a singleton guard at D distinct addresses chosen from 4j+1, 4j+2, 4j+3 whose factors are informative, with the same choices for every j. The address triples are disjoint, and the two possible symbols in each singleton query differ. Hence distinct masks differ on at least D reports.

The lower bound is adaptive and does not require any restriction on the number of allowed queries. Compare the empty mask and the mask with only its final bit set. Only the last three addresses can distinguish them and their precise responses there are 1 versus 2, 3 or 4, unless the guard ignores the last bit. Along a proposed common transcript erase the first e separating queries (or all that occur if fewer). At each remaining separation alternate which candidate's honest value to report. Their two mismatch counts stay at most t when there are at most 2t+e total separations, so the same path remains compatible with both candidates. This generalizes the [four-bit distinct-address impossibility](https://github.com/eliottcassidy2000/math/blob/90b1fb6c75f0385636d3644b53a3afcadefccec1/research/gilbreath-four-mask-distinct-address-and-pair-bank-limits.md) to every width and erasure/lie mix. The bound is feasibility, not an exact minimum number of reports at other widths and distances.

A related adaptive counting bound: if every query has at most A distinct honest answers, any n-read protocol correct for all masks under these faults must satisfy 2^M≤A^(n−2t−e). Otherwise some prefix of n−2t−e honest answers has two masks, and its last 2t+e steps admit a common erased/alternate transcript. This adds an explicit fault surcharge to the [one-report alphabet capacity bound](https://github.com/eliottcassidy2000/math/blob/02551a1088cc086975d90fae6d7bad0671f90dce/research/gilbreath-guarded-palette-exact-integer-alphabet-asymptotic.md) even when address repeats are allowed. None of these finite reporting results is an assertion that a prime mask occurs.
