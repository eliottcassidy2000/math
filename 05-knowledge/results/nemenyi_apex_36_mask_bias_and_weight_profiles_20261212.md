# The shortest 34-contact tournament reader has exactly two nonzero biases

[Hadamard proved](https://github.com/eliottcassidy2000/math/commit/22596c374289ead98af3788d672d00d6795ff8ad) that a fair one-apex Hamilton-path mean bank is exactly a sign matrix with orthogonal contact columns of equal signed sum, and that the minimum for 34 columns is 36 rows. [Euler classified the 56-row, 55-contact case](https://github.com/eliottcassidy2000/math/commit/bb9fbd214193c4d4aa8083a5b914051d8df045b5). Here the other Fibonacci wing has one additional bias and a quite different forced mask profile.

Up to globally reversing signs, the common mean in the 36-row, 34-contact bank is **0, 1/18, or 1/6**. The two nonzero values force the following distributions, where weight means number of plus contacts:

| Common mean | Rows grouped by contact weight |
| --- | --- |
| 1/18 | 18 rows of weight 17, 17 rows of weight 18, 1 row of weight 34 |
| 1/6 | 12 rows of weight 19, 18 rows of weight 20, 6 rows of weight 21 |

All three means occur. In particular a smallest exact reader can lack **every** balanced contact mask and never use the all-plus mask. This result is for the universal mean, not the named-seam count or its law.

## Two missing columns

Let A be the 36-by-34 sign matrix with orthogonal columns. The Gram matrix `G=36I−AAᵀ` of the missing part has rank two, diagonal 2 and even integral off-diagonal entries (there are 34 recorded entries per row). In a real two-dimensional Gram representation, these row vectors have length √2 and pairwise dot products in {−2,0,2}. Hence they all lie on two perpendicular axes. Rotate them so both axes run along diagonals in the coordinate frame. The two coordinate columns then consist entirely of ±1; call them a,b. The full square matrix H satisfies `HHᵀ=36I` and hence `HᵀH=36I`. No extendibility assumption was needed.

Let m be the common column sum of A, nonnegative after globally reversing signs. It is even. Independently negate and swap the new columns so their sums satisfy t≥u≥0. Parseval and the joint four-cell counts for the two new columns give

    34 m² + t² + u² = 36²,
    t+u ≤ 36,
    N_{αβ} = (36 + α t + β u)/4     for α,β = ±1.

The inequality follows from the cell with α=β=−1. The finite square test below, just m∈{0,2,4,6}, leaves (m,t,u)=(0,36,0),(2,34,2),(6,6,6). The test would admit the spurious sorted pair (26,22) at m=2 without the cell inequality. At m=4 division by 4 would make 188 a sum of two squares; such a sum is divisible by 4 only if both squares are, leaving 47, impossible modulo 4.

For m>0, multiply the full column-sum vector by H to get `36·1`. Thus in a row having (a,b)=(α,β), the signed sum of the 34 contacts is `(36−α t−β u)/m`. Combine with the exact cell counts above to get the displayed profiles. At m=6 the completed square is a regular Hadamard matrix, after signing both added columns as prescribed. Conversely every regular order-36 Hadamard matrix with positive sums 6 yields the maximal-bias solution after deleting any two columns.

## Explicit constructions and archive bridge

The [order-36 Williamson permanent audit](https://github.com/eliottcassidy2000/math/blob/9540d76d65bfd7727ad3d8932b9f03aa4c385df9/05-knowledge/results/wang_hadamard_permanent_orbit_compression_20261210/WILLIAMSON-36-NONVANISHING.md) used four commuting symmetric circulants to certify a different invariant. Here that same structure produces a maximally biased tournament reader, rather than a permanent certificate. Use order-nine circulants A,B,C,D with minus sets `{0,±k}` for k=1,2,3,4 respectively and put them into the quaternion array

    A  B  C  D
   -B  A -D  C
   -C  D  A -B
   -D -C  B  A

Their off-zero autocorrelations add to zero. Negating the first block column brings all row and column sums to +6. Delete any two columns. This explicit witness does not require a classification of regular matrices; for a separate literature construction see [Janko's order-36 Bush-type matrix](https://doi.org/10.1006/jcta.2000.3166). For m=0 normalize a column to all plus by row sign flips and retain any 34 other columns. For m=2 start with that normalized square, flip one row, then sign the nonconstant columns to have sum +2 and retain any 34 of them.

The role split is analogous to the two-dimensional block and leftover constant correction in [Littlewood's 24-site covariance result](https://github.com/eliottcassidy2000/math/commit/20d876174c0856a777001970080cf674bcb4df12), but there is no identification of the two linear operators. Here keeping the two omitted signs yields the complete profile through a two-by-two integer table, while keeping only the diagonal norm would allow the false (26,22) candidate.

## Exact replay (JavaScript)

```js
const neg=[1,2,3,4].map(k=>Array.from({length:9},(_,i)=>i===0||i===k||i===9-k?-1:1));
const B=[[1,2,3,4],[-2,1,-4,3],[-3,4,1,-2],[-4,-3,2,1]];
const C=Array.from({length:36},(_,i)=>Array.from({length:36},(_,j)=>{
 const x=B[Math.floor(i/9)][Math.floor(j/9)];
 return Math.sign(x)*(j<9?-1:1)*neg[Math.abs(x)-1][(j-i+36)%9];
}));
const sum=a=>a.reduce((x,y)=>x+y,0);
const transpose=A=>A[0].map((_,j)=>A.map(r=>r[j]));
if(C.some(r=>sum(r)!==6)||transpose(C).some(r=>sum(r)!==6))throw Error("regularity");
const D=C.map(r=>r.map(v=>v*r[0]));
const E=D.map((r,i)=>r.map((v,j)=>v*(i===0?-1:1)*(j===0?1:-D[0][j])));
for(const [H,m,target] of [[D,0,null],[E,2,[[17,18],[18,17],[34,1]]],[C,6,[[19,12],[20,18],[21,6]]]]){
 const cols=transpose(H), keep=m===6?cols.slice(2):cols.slice(1,35);
 for(let i=0;i<36;i++)for(let j=0;j<36;j++)if(sum(cols[i].map((v,k)=>v*cols[j][k]))!==(i===j?36:0))throw Error("Gram");
 if(keep.some(c=>sum(c)!==m))throw Error("bias");
 const hist=Array.from({length:35},()=>0);
 for(const row of transpose(keep))hist[(34+sum(row))/2]++;
 if(target&&JSON.stringify(target)!==JSON.stringify(hist.map((x,i)=>[i,x]).filter(([i,x])=>x)))throw Error("profile");
}
let opts=[];
for(let m=0;m<=6;m+=2)for(let t=0;t<=36;t+=2)for(let u=0;u<=t;u+=2)if(t+u<=36&&t*t+u*u===1296-34*m*m)opts.push([m,t,u]);
if(JSON.stringify(opts)!=="[[0,36,0],[2,34,2],[6,6,6]]")throw Error(opts);

```
