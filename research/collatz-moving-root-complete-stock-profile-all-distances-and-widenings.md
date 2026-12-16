# Complete length profile of the moving-root 30-wrap absolute code

**Proved, including odd distances and all actual widening scales.** Let D=4^k with k≥0, so the 30-wrap mask stock on the widened moving-root board is D times the original stock. Then the minimum number of distinct literal products for distance d is 10 at d=1, 11 at d=2, and for every integer 3≤d≤540D,
```
max( ceil((37d + 5·[d odd])/8), 5d−72D, 6d−504D, 7d−972D ).
```
Greater distance is impossible. On the base board this completes all distances not already covered by the [even-regime census](https://github.com/eliottcassidy2000/math/blob/a56025ff960f877b0277012f772603b523ddca60/research/collatz-moving-root-stock-three-regimes-and-exact-even-banks.md), the [middle-interval integer banks](https://github.com/eliottcassidy2000/math/blob/804781d857360fe15442ec8b9121e367b4b732c8/research/collatz-moving-root-middle-stock-six-slope-exact-interval.md) and the [terminal banks](https://github.com/eliottcassidy2000/math/blob/680b847922483fa68b3df300b402b30083d7f2ef/research/collatz-thirty-wrap-stock-seven-slope-exact-fixed-and-moving-ranges.md). The first scaled stock regime was also closed independently in the [independent scaled five-slope proof](https://github.com/eliottcassidy2000/math/blob/dfef719ba8ae9f2edc40a4876f69235120ad77a4/research/collatz-widened-five-slope-single-integer-exception.md). In particular the only surcharge above the three stock lines between 192D and 540D is **one cell at distance 192D+1**. This is absolute incidence recovery with a selected-product wrap cap; it does not require a square-root aperture, nor model the raw hidden-order decoder.

## Lower bounds and base witnesses

Rank gives ten cells for distance one. Puncturing any one row preserves injectivity at distance two, so eleven cells are necessary. For higher distance use the [37-unit cut certificate and its five parity charges](https://github.com/eliottcassidy2000/math/blob/99833cb142b2863c6d2b06982746f38b19a32079/research/collatz-thirty-wrap-odd-distance-parity-surcharge-and-sharp-forty-three.md), the [forced-mask five-slope bound](https://github.com/eliottcassidy2000/math/blob/5266bc12de21947e80c24e2906e05a922ebadbe6/research/collatz-moving-root-finite-capacity-540-and-mask-shortage-surcharge.md), and the two stock-weighted certificates below. The singleton site 9 has only 540D informative products, hence is the global ceiling. The [stock dilation theorem](https://github.com/eliottcassidy2000/math/blob/cffa2bfb03418611cfd20e8b8dc066bf0c4b0cc1/research/collatz-widened-moving-root-exact-stock-dilation.md) applies on both rails.

[Integer witnesses at each base distance 1 through 468](https://github.com/eliottcassidy2000/math/blob/fd111c34201dea2fc7712ee1d7e4de45fff8269f/research/data/collatz-moving-root-stock-integer-witnesses-1-468.txt) are attached as mask-count data. Each row is checked against all 1,023 nonzero differences, with no solver required to verify the result; for 469–540 use the cited terminal witnesses. These are actual product banks: the [common-root fixed-prime CRT lift](https://github.com/eliottcassidy2000/math/blob/e05c5d47fe62c71e0f1b254aee406e725903a424/research/collatz-moving-root-exact-thirty-wrap-stock-horizon-192.md) factors each finite strip item with its own prime for all sufficiently large roots of one progression. One may factor the whole stock first. Thus achieving a count vector means selecting that many **different products** on one literal board, not reusing a product.

## Integer mixing across every part of the scaled profile

Add D base count vectors. Their mask counts fit the D-fold stock; their cut distances add. Above 194D use base d_i=floor(d/D) and ceil(d/D), with the required multiplicities, on any one of the three affine regimes [194,432], [432,468], [468,540]; there is no gap at the integer boundaries. This agrees with the existing [scaled terminal mixing proof](https://github.com/eliottcassidy2000/math/blob/490ec03fb7a390bab19c76543a51edf646efcfc3/research/collatz-widened-stock-terminal-range-no-integrality-gap.md).

For 192D≤d<194D put Δ=d−192D. If Δ is even, use Δ/2 banks at 194 and the rest at 192. If Δ=1 use one 193-bank, which is the unique extra unit of cost. If Δ is odd and at least three, use one 195-bank, (Δ−3)/2 banks at 194, and the rest at 192. The parity cut proves the extra cost at Δ=1: ceil((37(192D+1)+5)/8)=888D+6, while the stock line gives 888D+5.

For 3≤d≤192D the active cost is the rounded 37/8 law with its odd parity charge. If d is divisible by eight, distribute its 8-blocks among D banks, at most 24 per bank. Otherwise put all the nonzero residue modulo eight in a single bank, leaving the other D−1 distances divisible by eight. For residues 1 and 2 the exceptional distances 1 and 2 have already been handled, so take the minimum residual bank at 9 or 10. For residues 3–7 its minimum is that residue. The residual bank can take as many further 8-blocks as fit below 192, and all remaining 8-blocks fit in the other D−1 banks because d≤192D. Rounding and the one parity surcharge apply only to the residual bank. Unused banks have all counts zero. This proves the claimed exact cost in the low range without assuming that arbitrary optimum banks add economically.

## Exact base-bank verifier

Save the integer-witness data linked above locally; the first row is the list of masks and each later row consists of two base-36 digits per count. Run this verifier as `node verify.js data.txt`.

```js
let caps={"1":4920,"2":984,"3":132,"4":648,"5":132,"8":3252,"9":264,"10":108,"16":4392,"18":132,"32":2976,"36":216,"48":252,"64":1296,"72":60,"80":144,"96":156,"128":444,"144":108,"208":108,"256":2208,"257":132,"258":60,"260":96,"386":132,"512":96,"520":144,"530":84,"584":72,"768":144};
const fs=require("fs"), [header,...rows]=fs.readFileSync(process.argv[2],"utf8").trim().split(/\r?\n/);
const a=header.split(",").map(Number), p=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1};
const W6=[1,2,4,8,16,32,64,128,128,256,512,895], S6=[144,208,386,530,584];
const W7=[1,2,4,4,8,32,32,64,64,128,128,256,512,779], S7=[5,36,72,96,208,260,386,584];
for(const [W,S,b] of [[W6,S6,504],[W7,S7,972]]){
 if(S.reduce((s,v)=>s+caps[v],0)!==b)throw Error("stock");
 for(const m of a)if(W.reduce((s,v)=>s+p(m&v),0)>2+2*Number(S.includes(m)))throw Error("dual");
}
if(rows.length!==468 || a.length!==30|| a.some(m=>!caps[m]))throw Error("format");
for(let i=0;i<rows.length;i++){
 const d=i+1, x=rows[i].match(/../g).map(w=>parseInt(w,36));
 let need=d<3?d+9:Math.max(Math.ceil((37*d+5*(d%2))/8),5*d-72,6*d-504,7*d-972);
 if(x.length!==a.length||x.some((v,j)=>v>caps[a[j]])||x.reduce((s,v)=>s+v,0)!==need)throw Error("counts "+d);
 for(let v=1;v<1024;v++)if(x.reduce((s,n,j)=>s+n*p(a[j]&v),0)<d)throw Error("distance "+d);
}
```
Doubling the six- and seven-slope cut weights is why the replay uses integers only. At general widening D, each exceptional mask's capacity becomes D times the displayed capacity, so the corresponding subtractions become 504D and 972D.
