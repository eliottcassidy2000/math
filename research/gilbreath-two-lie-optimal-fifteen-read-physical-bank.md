# Two silent lies on the 128 actual-prime lanes: optimal fixed 15-read bank

Extends [Hadamard's one-error address bank](https://github.com/eliottcassidy2000/math/blob/c64c8627208edc2d63227584abad0aafa8cf9ff6/research/hadamard-gilbreath-optimal-dyadic-phase-address-bank.md), the [Gray one-lie/erasure construction](https://github.com/eliottcassidy2000/math/blob/6100b49fff1bb96a4c081a7c370593ca7b806dd7/research/hadamard-gilbreath-gray-phase-lie-erasure.md), and [Weil's actual consecutive-prime full fibre](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md). Allow two wrong reports, never reread a physical cell. The exact fixed-bank optimum is **15**, with depth at most30. If all eight base phase cells must be kept, the optimum is **16**.

## 1. Optimal 15 physical cells

The base row at depth25 has length15, parity period8, with even phase vector x. A later parity read at (25+s,i) is the linear functional with cyclic binomial support M(s,i) = XOR_(j subset s) e_((i+j) mod8). Hence all fixed physical banks are binary linear codes on this seven-dimensional marked fibre. A bank correcting two lies must have distance at least5.

Here is a 15-cell bank, using relative depths and zero-based positions:
```
1 2
1 3
0 7
0 0
3 1
0 5
0 6
4 3
5 1
2 0
1 4
2 1
0 1
5 0
2 4
```
The 15 distinct cells have the following difference-weight enumerator over all 127 nonzero even phase differences: 16,28,24,21,16,12,8,2 at weights5 through12 respectively. Thus nearest-codeword decoding corrects any two wrong reports. No base cells at positions2,3,4 are needed.

## 2. Fixed lower bound, without a search

At most13 reads cannot satisfy the sphere inequality 2^q≥128(1+q+binom(q,2)), even for adaptive binary questions. For fixed q=14 the induced binary linear code has dimension7 and distance≥5. If the distance were at least6, puncture once to get length13, dimension7, distance≥5, again impossible by the sphere inequality.

Otherwise choose a word w of weight5. Project onto the nine positions outside its support. The projection kernel is exactly the span of w: any other nonzero kernel word must have weight≥5 and hence equal w. So the projected code has dimension6. For each nonzero projected word choose one of its two lifts (differing by w) with at most two ones inside the five-position support. Its full weight is at least5, so projected weight is at least3. This would be a binary length9 dimension6 distance3 code, requiring 64·(1+9)=640 distinct words in only 512 positions. Contradiction. This proves 15 is optimal among all fixed linear reads, hence among all fixed physical later-row reads. Adaptive 14 reads are not excluded by this linear-code argument.

## 3. Keeping the whole base costs one extra read

The mask palette on the length15 lane has exactly 35 nonzero functions modulo the even-phase constraint (a mask and its complement agree). Once the eight base reads are present, a weight2 phase difference needs at least three extra hits, and every weight4 difference at least one. Weight6 and8 already satisfy distance5.

The following eight extra cells give distance5 with the eight phase reads:
```
3 3
3 1
4 2
3 0
5 0
2 7
6 0
1 3
```
The 127 difference weights have multiplicities 13,18,16,27,26,14,8,4,1 at weights5 through13.

To exclude seven checks exhaust all seven-element multisets of the 35 masks, even allowing unphysical repeated copies. Maintain three 28-bit masks for phase pairs hit once, twice, thrice; maintain a 35-bit mask for equipartition differences hit at least once (one representative per complementary four-set). Each extra read can hit at most16 phase pairs. The bounds below are exact monotone pruning, not heuristic filters. No multiset succeeds. Thus a base-preserving bank needs at least16 reads.

```js
const pc=x=>{x=x>>>0;x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0F0F0F0F)*0x01010101)>>>24};
function support(s,i){let m=0;for(let j=0;j<=s;j++)if((j&s)===j)m^=1<<((i+j)%8);return m}
let ms=[...new Set(Array.from({length:15},(_,s)=>Array.from({length:15-s},(_,i)=>{let m=support(s,i);return Math.min(m,255-m)})).flat())].filter(Boolean);
if(ms.length!==35)throw Error("palette");
let pairs=[],quad=[];for(let d=1;d<256;d++){let p=pc(d);if(p===2)pairs.push(d);if(p===4&&d<255-d)quad.push(d)}
let A=ms.map(m=>pairs.reduce((a,d,i)=>a|((pc(d&m)&1)<<i),0)),B=ms.map(m=>quad.slice(0,32).reduce((a,d,i)=>a|((pc(d&m)&1)<<i),0)),C=ms.map(m=>quad.slice(32).reduce((a,d,i)=>a|((pc(d&m)&1)<<i),0));
let P=(1<<28)-1,Q=-1,Z=(1<<(quad.length-32))-1;
function dfs(j,k,a,b,c,u,v){
 if(k===0)return c===P&&u===Q&&v===Z;
 let need=84-pc(a)-pc(b)-pc(c);
 if(need>16*k||k===1&&b!==P||k===2&&a!==P)return false;
 for(let i=j;i<ms.length;i++)if(dfs(i,k-1,a|A[i],b|(a&A[i]),c|(b&A[i]),u|B[i],v|C[i]))return true;
 return false;
}
if(dfs(0,7,0,0,0,0,0))throw Error("seven extra checks");
for(let bank of [[[1,2],[1,3],[0,7],[0,0],[3,1],[0,5],[0,6],[4,3],[5,1],[2,0],[1,4],[2,1],[0,1],[5,0],[2,4]],[[0,0],[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[0,7],[3,3],[3,1],[4,2],[3,0],[5,0],[2,7],[6,0],[1,3]]]){
 let hist={};if(new Set(bank.map(x=>x.join())).size!==bank.length)throw Error("physical repeat");
 for(let d=1;d<256;d++)if(pc(d)%2===0){let w=bank.reduce((a,[s,i])=>a+(pc(d&support(s,i))&1),0);hist[w]=(hist[w]??0)+1;if(w<5)throw Error("distance")}
 console.log(hist);
}
```

The three historical links are the K4 XOR root-check rule (phase differences are labeled two-edge cuts), the Golay syndrome/error-support packing (here the residual code on the complement gives the decisive lower bound), and the marked Ferrers lattice difference (two error correction requires abandoning three of the eight original coordinates rather than simply appending redundant rows). This recovers parity exactly on the actual 128 consecutive-prime competitors, not integer heights or the Gilbreath leading-wall conjecture.
