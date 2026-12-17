# Sharp mixed-fault and two-error pooled budgets for the pinned Gilbreath audit

Keep the [exact-endpoint depth-eight model and its 25-clique](https://github.com/eliottcassidy2000/math/blob/f38b62da95acd44db1835e5059c07df7cd133ce4/research/gilbreath-depth-eight-shared-xor-certification-and-one-error.md): the first prime is 2, all seven earlier wall values are 1, the exact terminal prime is public to the decoder, and the inputs may skip primes. The fixed bank of binary functions of the input is **independent of that terminal prime**. One fault spoils one report, not a physical source bit reused by several reports. Under these conventions the sharp budgets with either input mod 32 or mod 64 are:

| Faults | Required distance | Arbitrary fixed binary reports |
|---|---:|---:|
| One wrong and one flagged erasure | 4 | **10** (linear XOR suffices) |
| Two wrong | 5 | **12** |
| Two wrong and one flagged erasure | 6 | **13** |

The last two optima allow nonlinear Boolean reports. We give separate linear upper bounds 13 and 14 with input mod 64, without claiming they are sharp among all linear maps of the raw inputs.

## One mixed fault: extend the nine-report banks

At either input precision a nine-report linear bank of distance at least three is known: [mod 32](https://github.com/eliottcassidy2000/math/blob/94a615378542b5d63524e6d09764e02ede0b63f9/research/gilbreath-pinned-depth-eight-mod32-nine-pooled-error-checks.md), [mod 64](https://github.com/eliottcassidy2000/math/blob/f38b62da95acd44db1835e5059c07df7cd133ce4/research/gilbreath-depth-eight-shared-xor-certification-and-one-error.md). Adjoin the total parity of the outputs to make every odd distance even. This suffices for one wrong plus one erasure, equivalently any three flagged erasures. The mod-32 extension also has the [two-even-block characterization](https://github.com/eliottcassidy2000/math/blob/e3363b3eef3b56cce20b44f6f7a67961c971f366/research/gilbreath-mod32-unique-ten-report-mixed-fault-bank.md).

## Two errors: use the shortened octacode instead of another linear parity

The conflict graph's 25-clique obliges any terminal-independent bank to give at least 25 codewords with the required mutual distance. The classical table in [Best–Brouwer–MacWilliams–Odlyzko–Sloane](https://neilsloane.com/doc/Me54.pdf#page=1) gives A(9,4)=20 and A(12,6)=24. For distance five, A(11,5)=A(12,6) by appending a parity coordinate in one direction and puncturing in the other. These forbid length 9 at distance four, length 11 at distance five, and length 12 at distance six, respectively.

For the two remaining upper bounds, five clean messages suffice before encoding. At mod 32, the mod-32 prefix word identifies all 28 possible inputs, so assign them distinct five-bit labels by a fixed lookup. At mod 64 use the five previously verified XORs; their joint report identifies all 28 inputs. Encode each label with the explicit length-13 distance-six code below. It is obtained from the Z/4 octacode by fixing the first three binary coordinates of its Gray image to zero and deleting them. Puncture one additional coordinate to get length 12 and distance five, a [Nadler code](https://scispace.com/pdf/a-new-description-of-the-nadler-code-corresp-1rhlo7hi41.pdf). The replay checks **every** pair of the 32 encoded words directly, so construction correctness does not require importing octacode theory. The mod-64 encoding uses only quadratic Boolean operations on its five pooled bits, since low-digit carry into the high bit of a mod-four sum is the XOR of pairwise products of the low digits. It does not need to run a terminal-prime decision tree at the encoder.

For linear-only reports at mod 64, the script also verifies a simple 13-bit code of distance five by multiplying a five-bit polynomial by x⁸+x⁷+x⁶+x⁴+1 over F₂. Append total parity for distance six at length 14. The nonlinear improvement here is a proved optimum over all fixed Boolean functions, not a proof that a direct linear map of all available source bits cannot match it.

## Exact replay

```js

function wt(x){let n=0;for(;x;x&=x-1)n++;return n;}
function dist(W){return Math.min(...W.flatMap((x,i)=>W.slice(i+1).map(y=>wt(x^y))));}
const G=[[1,0,0,0,2,1,1,1],[0,1,0,0,3,2,1,3],[0,0,1,0,3,3,2,1],[0,0,0,1,3,1,3,2]],gray=[0,2,3,1];
function nadler13(z){
 const a=[0,z&1,(z>>1)&3,z>>3];let y=0;
 for(let i=0;i<8;i++){
  const x=a.reduce((s,v,j)=>s+v*G[j][i],0)%4;y|=gray[x]<<(2*i);
 }
 if(y&7)throw Error("shortening");
 return y>>3;
}
const P13=Array.from({length:32},(_,i)=>nadler13(i)),P12=P13.map(x=>x>>1);
if(dist(P13)!==6||dist(P12)!==5)throw Error("nonlinear bank");
const L13=Array.from({length:32},(_,x)=>[0,1,2,3,4].reduce((m,j)=>m^(x>>j&1?0b111010001<<j:0),0));
if(dist(L13)!==5||dist(L13.map(x=>x|((wt(x)&1)<<13)))!==6)throw Error("linear bank");

```
