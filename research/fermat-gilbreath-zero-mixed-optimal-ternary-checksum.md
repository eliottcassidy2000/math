# One trit is the exact checksum alphabet for one wrong prefix

Start from [the fixed optimal erasure bank](https://github.com/eliottcassidy2000/math/blob/a3f7ec278df8491a699b0bb9f10ed0c7c64b8fc7/research/gilbreath-zero-mixed-output-optimal-prefix-reading.md) on k independent blocks (A,A+B,B+C,C), with A,C=±1 and B=0,±2. Read the three internal prefixes per block and the final total, exactly as in that bank.

**One trit suffices and one bit cannot suffice.** The extra symbol is the sum of the second and third internal prefixes over all blocks, modulo 3. No final-total term is needed. One arbitrary wrong symbol, including the trit itself, is correctable. For two arbitrary wrong symbols the number of additional trits is instead Theta(log k), for this same fixed prefix bank.

## The five two-cut patterns

The four prefix increments in a block are (A,2A+B,2A+2B+C,2(A+B+C)). The last is always a multiple of four. At the first differing block, a nonzero block-total difference forces the first prefix of the next block to differ, since its local A difference is at most two. If there are just two differences and this next block exists, its second and third prefixes have to agree, and its total must bring the accumulated difference back to zero: otherwise either the following first prefix or the final total differs. If the first block has equal total, its two differences stay within that block. If it is the last block, the second difference may be the final total instead.

Enumerating the differences of the twelve four-tuples gives these five distance-two types, after choosing the sign of the first difference to be positive:
| Changed cuts | Differences |
|---|---|
| second, third internally | (2,2) |
| first, second internally | (2,2) |
| first, third internally | (2,−2) |
| third, next first | (2,2) |
| third, final total | (2,4) |

The checksum differences are respectively 4, 2, −2, 2, 2, all nonzero modulo 3. Larger distances already need no repair. For the lower bound, freeze all but one block. Its three internal-prefix triples (−1,−2,−1), (−1,0,1), (1,0,−1) have equal total 0 and pairwise distance exactly two. Any one added symbol must distinguish every pair even if it is nonlinear, so at least three values are necessary.

The local table can be reproduced directly:
```js
const blobs=[];for(let A of [-1,1])for(let B of [-2,0,2])for(let C of [-1,1])blobs.push([A,2*A+B,2*A+2*B+C,2*(A+B+C)]);const dif=[...new Map(blobs.flatMap(a=>blobs.map(b=>{const t=a.map((r,i)=>r-b[i]);return [t.join(),t]}))).values()];const R=new Map;function add(i,j,x,y){if(x<0){x=-x;y=-y};let k=[i,j,x,y].join();R.set(k,[i,j,x,y]);}for(const [x,y,z,t]of dif){const d=[x,y,z],U=d.map((a,i)=>a?i:-1).filter(i=>i>=0);if(U.length===2&&t===0)add(...U,...U.map(i=>d[i]));if(U.length!==1||!t)continue;const i=U[0];add(i,4,d[i],t);for(const [A,B,C,T]of dif)if(B+t===0&&C+t===0&&T+t===0)add(i,3,d[i],A+t);}
if(R.size!==5)throw Error("local table");
for(const [i,j,x,y] of R.values()){
 const w=[0,1,1,0,0];
 if((w[i]*x+w[j]*y)%3===0)throw Error("checksum");
}
```
An exhaustive three-block replay also separated all 5,616 unordered prefix pairs at distance two.

## Two errors cost logarithmically many trits

Fix a baseline where every block is the first word of the equal-total triangle. For each of the k blocks separately use the second word there and leave the rest fixed. The k single-block variants are pairwise distance four in the base bank, and each has distance two from baseline. With q additional trits, they must have distinct side words at distance at least three from the baseline side word. Hence
```
k <= 3^q − (1 + 2q + 4 binom(q,2)).
```
This lower bound permits arbitrary nonlinear checks.

For an explicit upper bound take a prime ell>16k+20 and ell=O(k), by [Bertrand's postulate](https://acta.bibl.u-szeged.hu/13396/). Label the 3k+1 prefix coordinates by distinct field elements and take four moment checks of degrees 0,1,2,3 in those labels, modulo ell. Each integer coordinate difference has magnitude less than ell, so any nonzero prefix difference of weight at most four has a nonzero moment by Vandermonde independence. Represent the four residues with fixed-length base-three digits and physically include three copies of every digit. Any nonzero moment contributes side distance at least three. Since the base bank already has distance two, the combined code has distance at least five; a base distance of at least five needs no protection. This uses at most 12 ceil(log_3 ell) trits. The copies are separate transmitted checksum coordinates, not a rereading of any source prefix; if repeated functionals are disallowed, this upper-bound implementation is not claimed.

This is a code on integer transport rows under a fixed zero-mixed alphabet. It does not produce editable prime tapes or an anchored Gilbreath proof.