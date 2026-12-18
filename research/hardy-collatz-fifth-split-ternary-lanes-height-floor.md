# Two predecessor reads split the fifth-split height floor into ternary lanes

In the [least-gap 0110 target-adjacency chart](https://github.com/eliottcassidy2000/math/blob/7b88f8442eead3545591de1bbe2d614730cb1bc5/research/collatz-0110-split-target-adjacency-one-residue.md), keep m=25339+24576t and p=45217+49152t=2m−5461. The [paired forward height bound](https://github.com/eliottcassidy2000/math/blob/31515b89723f8f0d74a3f9298ca34af422d4a25c/research/hardy-collatz-0110-affine-tail-height-floor-684209.md) applies everywhere. An elementary named **reverse** test strengthens it on five out of the nine ternary lanes.

| Offset t modulo 9 | Required odd height in any cycle in the chart |
| --- | --- |
| 0,2,5,8 | at least (16p−1)/3 = (32m−87377)/3 |
| 1 | at least (32p−11)/9 = (64m−174763)/9 |
| 3,4,6,7 | no stronger assertion here than the forward bound |

The [bounded parameter replay](https://github.com/eliottcassidy2000/math/blob/9c2bd54bda65a6b748e81ac2877dbdd14e8dc2f0/research/hardy-collatz-144-1440-fifth-split-rank-fence.md) already excludes every t<2²⁴ in this chart. On those surviving lanes the corresponding ratios are therefore strictly above **10.66666659** and **7.11111106**, respectively. These are necessary height floors, not realizations or a proof that the remaining lanes survive all tests.

## Two inverse steps

Since p is 1 modulo 3, its potential odd predecessor uses even halving exponent. If its exponent is at least four, that predecessor already reaches (16p−1)/3. Otherwise it is r=(4p−1)/3=60289+65536t. If t≡2 mod 3, p≡7 mod 9 and r is divisible by 3, impossible on a positive cycle.

For t≡0 mod 9, r≡7 mod 9. Its own exponent is even, and the two-halving predecessor would again be divisible by 3. Thus the predecessor of r reaches (16r−1)/3, above (16p−1)/3 since r>p. For t≡1 mod 9, r≡5 mod 9. Its exponent is odd, and the one-halving predecessor is divisible by 3. Three or more halvings yield at least (8r−1)/3=(32p−11)/9. The alternative of at least four halvings immediately into p is higher than this last bound.

## Which 1440 receipt carries the lane?

The two archived receipts distinguish independent coordinates: the [144-wrap Petersen bank](https://github.com/eliottcassidy2000/math/blob/e80bae02d406cef5f7f00f7dad8a73a6bc38c769/research/collatz-petersen-quarter-phase-144-wrap-sixteen-raw.md) distinguishes literal reads from support, and the [1440 tournament slot](https://github.com/eliottcassidy2000/math/blob/e80bae02d406cef5f7f00f7dad8a73a6bc38c769/05-knowledge/results/prime_quotient_collatz_branch_code_20261201/README.md) distinguishes when a hidden mark first appears. Here **offset t modulo 144 or 1440** already reads t modulo 9 and can choose the appropriate lane. The **raw minimum modulo 1440** reads only t modulo 15, as in the [offset versus raw residue comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/f9d6f831e52a48cf2af704ef6dfb600fce21a81a/abstract-concepts/collatz-144-1440-offset-versus-raw-residue-test.md). For example t=0 and t=15 agree on the raw 1440 phase but are in different rows (equally, t=2^24 adjusted to the desired residue and a shift by 120 if the initial binary phase t≡0 mod 8 is also imposed; e.g. t=216 and t=336). A raw read modulo 27, or 432=3·144 if preserving the surrounding ambient clock, restores the full lane: the slope 24576 has exactly one factor of 3. Adding an extra 5 is not the test that buys these height witnesses.

## Exact check

```js
const M=25339n+24576n*(2n**24n),P=2n*M-5461n;
if((16n*P-1n)*10n**8n<=1066666659n*3n*M ||
   (32n*P-11n)*10n**8n<=711111106n*9n*M)throw Error("height");
for(let t=0n;t<9n;t++){
 const p=45217n+49152n*t,r=(4n*p-1n)/3n;
 if(p%3n!==1n||((r%3n===0n)!==(t%3n===2n)))throw Error("first gate");
 if(t===0n&&(r%9n!==7n||((4n*r-1n)/3n)%3n!==0n))throw Error("second even gate");
 if(t===1n&&(r%9n!==5n||((2n*r-1n)/3n)%3n!==0n))throw Error("second odd gate");
}
```
