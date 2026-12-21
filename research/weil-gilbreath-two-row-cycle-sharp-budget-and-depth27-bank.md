# Exact two-row fault budget and a shallower optimal Gilbreath bank

On the [128 actual-prime depth-25 lanes](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md), the fixed budget for one wrong parity report is **15** using only depth 25, **12** using depths 25–26, and **11** using depths 25–27. The surprisingly shallow 11-read bank drops three base-phase reads; if all eight are compulsory, [Euler's exact minimum last depth is 30](https://github.com/eliottcassidy2000/math/blob/c2b96dbd163d132962f9a3efed35c3e6a03d155b/research/euler-gilbreath-optimal-uniform-dyadic-parity-depth.md). The new two-row optimum is for fixed banks; we do not claim the two-row adaptive optimum.

## Exact two-row budget at any even h>=6

In a full even-parity h-phase fibre, each first-row query reads one phase vertex and each next-row query reads the XOR of two adjacent vertices on the phase cycle. Write a_i,b_i for their multiplicities. An even support S gives transcript weight equal to the vertex weight of S plus the edge cut weight of S. For required distance B>=2, take S={i,i+1} and sum the h inequalities. Every vertex and edge report is counted exactly twice, so the total budget is at least hB/2.

This is sharp if the two rows have enough named cells:
* For B=2k, read each vertex v=ceil(2k/h) times and each edge k-v times. A proper nonempty even support includes at least two vertices and crosses at least two edges. The whole cycle instead gives hv>=B.
* For B=2k+1>=3, let v=max(0,ceil((2k+1-h/2)/h)). Then v<=k-1 for h>=6. Read each edge k-v times and each vertex v times, plus one more at alternating vertices. A proper nonempty even support hitting an extra mark weighs at least 2v+1+2(k-v). A support missing all extra marks is independent, so crosses twice as many edges as vertices and weighs at least 2(2k-v)>=B. The whole cycle weighs hv+h/2>=B.

For B=1 use h-1 reads, by dimension and the even phase constraint. For e wrong reports and u announced erasures, B=2e+u+1. At h=8, checking all eight next-row edges and four alternate depth-25 sites attains 12 for one wrong report. Reading every phase and edge once attains **16** for one wrong report plus one erasure, again exact in the two-row model. Later unrestricted rows instead allow [12 reads for that combined fault](https://github.com/eliottcassidy2000/math/blob/e90d4b1e36c78769177a62552e705c06f47db194/research/nemenyi-gilbreath-depth25-twelve-read-erasure-repair.md). The two-row sharpness here extends [Hadamard's graph criterion with all base phases retained](https://github.com/eliottcassidy2000/math/blob/e01c43c89c074338496af2be6b63a90e7fdf007b/research/hadamard-gilbreath-next-row-six-read-repair.md): the improvement comes from choosing how many direct reads to keep.

## The optimal 11 reads stop at depth 27

Read positions 0–4 at depth 25, positions 4–7 at depth 26, and positions 3 and 7 at depth 27, with zero-based positions. The last two are checks on phase pairs {3,5} and {7,1}. All these cells exist in the length-15 starting lane. Checking all 127 nonzero even differences gives distance three. Even arbitrary binary adaptive questions cannot achieve ten reports, since the 128 words each have 11 distinct transcripts under up to one wrong bit, exceeding 2^10. Each alternative error position gives a different transcript by considering the first answer at which the two error patterns differ. Since 11 is impossible using only the first two rows in a fixed bank, the shallowest last row of any optimal fixed bank is exactly 27.

The mathematical bridge from [Cauchy's centered span-two surgery](https://github.com/eliottcassidy2000/math/blob/881abc82725a82b8712894d3e1092e3004733829/research/cauchy-chan-pak-centered-span-two-linear-gap-census.md) is the eligibility of a new boundary crossing: one short skip-edge allows an extra pairing here, while there an arc reversal changes legal Hamilton runs. The [twin-apex seam](https://github.com/eliottcassidy2000/math/blob/b81173933fdac6ef2d5c0dcf6355d3e10d2abd75/research/hardy-chan-pak-strong-8415-and-twin-apex-seam.md) likewise changes after relaxing what information is kept at the endpoint. Neither operation changes the warning from the [integer splice rank](https://github.com/eliottcassidy2000/math/blob/91f00ae976fa72eb69f52326767d41d34a581f78/research/lagrange-gilbreath-two-centers-depth-two-smith-splice.md): the parity report does not recover integer magnitudes. These bulk-window statements do not bound growing prime runs.

```js
const parity=x=>{x^=x>>4;x^=x>>2;x^=x>>1;return x&1};
const bank=[[0,0],[0,1],[0,2],[0,3],[0,4],[1,4],[1,5],[1,6],[1,7],[2,3],[2,7]];
function dist(bank){let d=bank.length;
 for(let v=1;v<256;v++)if(!parity(v)){
  let w=0;
  for(let [row,i] of bank){let z=0;for(let j=0;j<=row;j++)if((j&row)===j)z^=v>>((i+j)%8)&1;w+=z}
  d=Math.min(d,w);
 }return d;
}
const next=Array.from({length:8},(_,i)=>[1,i]);
if(dist(bank)!==3 || dist(next.concat([1,3,5,7].map(i=>[0,i])))!==3 ||
   dist(next.concat(Array.from({length:8},(_,i)=>[0,i])))!==4)throw Error("distance");
```
