# Exact error-and-erasure budget with pooled Rule 90 frames

On the 18 homogeneous 59-label shapes of [Hardy's framed-cell problem](https://github.com/eliottcassidy2000/math/blob/8012e9eeb165a57ac30ccf3c2f6b39c5f7b54a5e/research/hardy_gilbreath_homogeneous_59_six_framed_rule90_cells_single_loss.md), permit a returned singleton bit to be an XOR of **at most three** named Rule 90 cells. The singleton address remains marked even if its bit is erased. For e erased frames and f wrong surviving bits, the exact minimum below is for returned data bits, not the number of raw source cells read or frame overhead.

| Required Hamming distance d=1+e+2f | Exact minimum pooled bits | Literal-cell bracket |
| ---: | ---: | ---: |
| 1 | 5 | 5 |
| 2 | 6 | 6 |
| 3 | 8 | 8–9 |
| 4 | 9 | 9–10 |
| 5 | 11 | 11–13 |
| 6 | 12 | at least 12 (not searched here) |

Thus eight returned bits suffice for one wrong bit or two marked erasures, nine for one wrong bit plus one marked erasure, eleven for two wrong bits, and twelve for two wrong bits plus an erasure. This is not correction of a compacted stream without frame marks.

## Lower and upper bounds

Two words are simultaneously consistent with one received record precisely when at most e disagreements can be erased and the remaining disagreements can be split into at most f changes from either word. This is equivalent to distance at most e+2f. The five- and six-bit lower bounds follow from injectivity before and after one fixed erasure. For distance three, a binary seven-bit word has eight points in its radius-one ball, so 18 words cannot fit with disjoint balls. For distance four, puncture one position and apply the preceding bound. For distance six at length eleven, sum the 153 pair distances: at most 11·81=891 since each position contributes at most 9·9; at least 153·6=918, impossible. A distance-five code at length ten extends to distance at least six at length eleven by the parity bit. Bounds at shorter lengths follow by padding.

The eight-bit codewords, as least-significant-first masks in the pinned shape order, are `[0,232,162,97,177,195,137,196,154,82,151,246,39,123,239,78,85,124]`. Appending a parity bit to each word gives the distance-four code. For distances five and six use 18 words from the 12-column Paley Hadamard construction over F11. This supplies an exact codebook here, as opposed to the older [Hadamard/Fourier sidecar](https://github.com/eliottcassidy2000/math/blob/6b26d73e1b255b52b9a168c48c45a80008453ca7/01-canon/theorems/THM-3396-four-bit-pairwise-independent-fourier-cone.md), which describes what cannot be reconstructed from only quadratic moments. Normalize the first row and column to +1; the other diagonal entries are −1, and off-diagonal entries are the quadratic character of column minus row modulo 11. Use the twelve rows and the negatives of the first six. In bit form their masks are `[0,2954,1814,3628,3162,2230,366,732,1464,2928,1762,3524,4095,1141,2281,467,933,1865]`. Distinct noncomplementary words are six apart, as the replay also verifies; puncture the first coordinate for distance five.

The point of the explicit pools below is that these target codes are actually implementable on the marked Rule 90 tape: each output has at most three sources. Pooling may repeat a source across outputs, and the channel errors are on outputs, not on a raw input that would be reused by several XORs. This separates measurement cost from returned data and is a concrete Paley tournament bridge: the same quadratic-residue orientation supplies the skew core used to protect the finite prime-gap observations. No statement about the full Gilbreath wall transfers.

## Exact replay

Use the [pinned enumerator](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js) through the end of `shapes()`, before `const S=shapes()`. All (depth,offset) pairs are zero-based.

```js
const H=shapes()[59].map(w=>w.slice(1).map((v,i)=>(v-w[i])/2)), rows=[H.map(r=>r.map(x=>x&1))];
while(rows.at(-1)[0].length>1)rows.push(rows.at(-1).map(r=>r.slice(1).map((x,i)=>x^r[i])));

const counts=(A)=>{const W=H.map((_,i)=>A.map(L=>L.reduce((b,[d,j])=>b^rows[d][i][j],0)));let m=A.length+1,h=Array(A.length+1).fill(0);
 for(let i=0;i<W.length;i++)for(let j=0;j<i;j++){const d=W[i].reduce((z,x,k)=>z+(x!==W[j][k]),0);h[d]++;m=Math.min(m,d);}return {m,h};};
const pooled=[[[[0,43],[18,13]],[[0,11],[31,21]],[[1,6],[8,24]],[[18,30],[28,7]],[[26,10],[27,24]],[[22,35]],[[0,0],[10,37],[45,11]],[[25,29],[30,10]]],[[[0,43],[18,13]],[[0,11],[31,21]],[[1,6],[8,24]],[[18,30],[28,7]],[[26,10],[27,24]],[[22,35]],[[0,0],[10,37],[45,11]],[[25,29],[30,10]],[[0,2],[24,29],[45,11]]],[[[0,40],[13,34]],[[24,9],[42,4]],[[14,7],[37,8]],[[0,3],[10,3],[12,34]],[[9,45],[18,9]],[[3,2],[38,16]],[[0,1],[41,9],[51,5]],[[7,38],[21,2]],[[0,5],[56,0]],[[0,10],[28,3]],[[21,23],[24,11]]],[[[1,41],[34,1]],[[0,40],[13,34]],[[24,9],[42,4]],[[14,7],[37,8]],[[0,3],[10,3],[12,34]],[[9,45],[18,9]],[[3,2],[38,16]],[[0,1],[41,9],[51,5]],[[7,38],[21,2]],[[0,5],[56,0]],[[0,10],[28,3]],[[21,23],[24,11]]]], literal=[[[14,23],[37,12],[49,6],[27,11],[30,13]],[[44,2],[22,22],[34,3],[9,3],[45,7],[39,10]],[[45,3],[33,4],[24,20],[36,2],[50,2],[20,9],[45,2],[12,42],[38,16]],[[13,1],[29,5],[24,10],[8,38],[13,33],[22,24],[33,19],[54,3],[48,0],[48,9]],[[41,11],[9,41],[29,20],[12,34],[46,5],[30,14],[45,8],[43,7],[34,17],[27,6],[2,7],[26,13],[29,19]]];
const assert=x=>{if(!x)throw Error("code certificate failed")};
const delta=pooled.map(A=>counts(A).m),raw=literal.map(A=>counts(A.map(p=>[p])).m);
assert(delta.join()==="3,4,5,6"&&raw.join()==="1,2,3,4,5");
assert(pooled.every(A=>A.every(L=>L.length<=3)));
console.log({pooled:pooled.map(A=>({length:A.length,arity:Math.max(...A.map(L=>L.length)),...counts(A)})),literal:literal.map(A=>A.length)});

```
