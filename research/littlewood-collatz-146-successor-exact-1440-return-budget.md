# Exact return pairs after the cheap-gap successor moves to 146

[Euclid's unit certificate at 110](https://github.com/eliottcassidy2000/abstract-structures/blob/b0645d61b806501b294b24714c1aae9f993c5708/abstract-concepts/collatz-square-mark-110-all-height-unit-obstruction.md) and [the sieve at 128](https://github.com/eliottcassidy2000/math/blob/5b1004c9f94db6ad6e29358b9131241413700c2a/research/littlewood-collatz-cheap-gap-successor-2340-exponent-sieve.md) leave 146 as the first unexcluded exponent. In [Cauchy's charge](https://github.com/eliottcassidy2000/math/blob/a575487bf8bc31ac0f82f3101b8023dc67f7cdf6/research/cauchy-collatz-144-1440-cheap-gap-global-return-charge.md), the same disjoint supports now give h−k≥3m+145r: k counts odd edges, h halvings, m marks, and r gaps of 12 ordinary moves. The surcharge increases by 36 at the single named successor.

For a nonconstant positive cycle with minimum ≥M=2^14, the product satisfies 3^k < 2^h < (3+1/M)^k. Since (3M+1)^1440 < 2(3M)^1440, the only possible h at k+h≤1440 is the bit length of 3^k. Exact testing gives:
    
| k | h | k+h | h−k | Mark cap for r=1 |
|--:|--:|--:|--:|--:|
| 253 | 401 | 654 | 148 | impossible |
| 306 | 485 | 791 | 179 | 11 |
| 453 | 718 | 1171 | 265 | 40 |
| 506 | 802 | 1308 | 296 | 50 |

No pair exists at budget 144. At budget 1440, two cheap gaps are impossible: the only row with h−k≥290 leaves room for two marks, but two cheap gaps need at least four. With no cheap gap the cap is 98. These are necessary shape tests, not orbit constructions.

```js
const M=1n<<14n;
if((3n*M+1n)**1440n>=2n*(3n*M)**1440n)throw Error();
let p=1n,q=1n,z=1n,out=[];
for(let k=1;k<=1440;k++){
 p*=3n;q*=3n*M+1n;z*=M;
 const h=p.toString(2).length;
 if(k+h<=1440 && q>(z<<BigInt(h)))out.push([k,h]);
}
if(String(out)!=="253,401,306,485,453,718,506,802")throw Error(out);
```
The same named global return pair has to pay all the marks. The norm at 146 remains open here.
