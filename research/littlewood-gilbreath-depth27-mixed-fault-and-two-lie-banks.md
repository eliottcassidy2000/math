# Depth-29 reports suffice for the optimal fixed five-bit fault banks

On either [actual depth-27 prime fibre](https://github.com/eliottcassidy2000/math/blob/10edcf867b088f2ff56e52f3e718b6ddc7a33af7/research/littlewood-gilbreath-depth27-chord-realization-nine-read-repair.md), one lie plus one flagged erasure costs exactly **10 reports**, even adaptively with arbitrary binary queries. Two lies cost **13 fixed linear reports** (adaptive budget here is only bounded between 12 and 13). The explicit banks use just depths 27,28,29 and the first seven positions of the initial lane. No rereads.

For the mixed budget the fixed bank below has distance four. To lower-bound adaptive reads, make the first answer a flagged erasure and use the [nine-report one-lie bound](https://github.com/eliottcassidy2000/math/blob/10edcf867b088f2ff56e52f3e718b6ddc7a33af7/research/littlewood-gilbreath-depth27-chord-realization-nine-read-repair.md) for the remaining complete fibre. The second bank has distance five, correcting two reported bits. Its 13-report lower bound does not need a named-cell enumeration: no binary **linear** [12,5,5] code exists, as follows.

## The Fano-plane obstruction to twelve fixed linear reads

If a length-12 dimension-5 code has minimum distance at least five, take a shortest nonzero word of weight d. Project off its support, whose kernel is precisely its own span (another supported nonzero word would have weight <d). The projected code has length 12−d and dimension 4. Each projected word has two lifts differing by the d-word; the lighter lift has at most floor(d/2) ones inside the support, so projected minimum distance is ≥ceil(d/2). If d≥6, a dimension-4 code of length at most 6 and distance≥3 violates the one-error sphere bound. Thus d=5 and the projection is a [7,4,3] Hamming code. Its parity check columns are the seven distinct nonzero vectors of F2³, so its seven weight-three words are precisely the Fano lines, and the seven weight-four words are their complements.

Each projected word has a well-defined linear image in V=F2⁵/<11111>, its five support coordinates up to complement. A weight-three projected word must map to a weight-two pair class: its two lifts have support weights 2 and 3. A weight-four projected word cannot map to zero. Thus the linear map from the Hamming code to V is injective or has kernel exactly the all-one word. If injective, the seven line images belong to a single affine hyperplane, by odd projected weight. If the kernel is the all-one word, they lie in one linear hyperplane, the image. Either hyperplane contains at most six pair classes: a nonzero linear functional on V is an even subset of the five positions, and on the ten pairs it cuts either four or six edges of K5. This contradicts the seven distinct line images. Shorter linear banks can be padded to length twelve, so they are also impossible. For arbitrary adaptive two-lie strategies, eleven still fails the transcript count 32·(1+11+55)>2^11; the stronger linear obstruction is not asserted adaptive.

## Physical bank checks

The coefficient bank is affine on either actual fibre; distance only depends on differences. Coordinates below are (depth−27, zero-based position). Testing all 31 nonzero differences gives exactly distances four and five. These exact finite recoveries do not certify integer heights or the infinite Gilbreath wall.

```js
const banks=[
 [[0,0],[0,1],[0,2],[0,5],[1,2],[1,3],[2,0],[2,1],[2,2],[2,3]],
 [[0,0],[0,1],[0,2],[0,3],[0,5],[0,6],[1,0],[1,2],[1,3],[2,0],[2,1],[2,2],[2,3]]
];
const B=[[1,2,4,8,16,19,21]];
for(let j=0;j<2;j++)B.push(B[j].slice(1).map((x,i)=>x^B[j][i]));
function parity(x){let z=0;while(x){z^=1;x&=x-1;}return z;}
const distances=banks.map(A=>Math.min(...Array.from({length:31},(_,a)=>A.reduce((v,[r,i])=>v+parity(B[r][i]&(a+1)),0))));
if(distances.join()!=="4,5"||banks.map(A=>A.length).join()!=="10,13")throw Error("banks");
```
