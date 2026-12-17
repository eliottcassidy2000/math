# Exact fixed noisy projective banks on two-prime clocks

A fixed affine-gate bank records one designated projective direction modulo M. Treat physical masks as distinct; no mask may be reread. Minimum Hamming distance d is the exact requirement for correcting t wrong binary reports and s flagged erasures, where d=2t+s+1. For the product of two **distinct first-power primes**, write m=p+1 and n=q+1 (take m≤n). There are just rows, columns, and single cells on the m×n projective grid, besides constant masks. The exact budgets are

| Required distance | Minimum reads |
|---:|---:|
| 1 | m+n−2 |
| 2 | m+n |
| 3 | mn+n |
| 4 | mn+m+n |
| 5 or more | impossible |

For M=6 this gives **5, 7, 16, 19**. At distance three the optimal banks keep every row and column mask, and omit a maximum matching of cells. There are n!/(n−m)! optimal banks. This is a different group geometry from the [mod-12 noise spectrum](https://github.com/eliottcassidy2000/abstract-structures/blob/13941489ba51b79cc2b8af91aa536a49556e9b0a/research/project03-mod12-projective-fixed-no-reread-distance-spectrum.md), whose dyadic branch has another level.

## Distance two at arbitrary M

In a prime-power coordinate, freeze all other coordinates to one line. Two leaves with the same parent are distinguished only by masks whose restrictions to the line are exactly one or the other leaf. If their hit multiplicities in the restricted bank are a_i and a_j, distance two requires a_i+a_j≥2. For each sibling group of size b≥2, sum over its pairs to obtain sum a_i≥b. (A first-power coordinate has a single sibling group consisting of all p+1 directions.) Thus every coordinate line needs at least as many full-depth restrictions as that coordinate has leaves. Average over coordinate lines and sum over coordinates as in the [clean fixed law](https://github.com/eliottcassidy2000/abstract-structures/blob/389a2d07066302e2548391ed2436a22c5784892e/research/project03-projective-mark-fixed-query-budget-all-moduli.md): a pure full-depth gate contributes 1, a pure shallow gate contributes 0, and a mixed gate restricting j≥2 coordinates contributes at most j/3^(j−1)<1. The denominator comes from the fraction of fixed lines that meet the cylinder in each other coordinate. Thus the lower bound is the sum of the leaf counts, attained by reading every leaf of every prime-power coordinate separately. Equality forces that bank. Distance one is the cited clean law.

## Distance three and four on the two-factor grid

For a pair in the same row, disagreement is the sum of the two column-read indicators and the two corresponding cell-read indicators. Each column's contribution to this pair is at most two. Similarly for a pair in the same column. At distance three, if one row mask is absent, then every cell in that row must be read (to get contribution at least one), and every other row mask and every other cell must be read (to get two in each comparison with the omitted row). The corresponding statement holds when a column mask is absent. Hence omitting a margin mask forces all cells and permits at most one missing row and one missing column. This costs at least mn+m+n−2, strictly worse than mn+n as m≥3.

With all margins present, omissions must form a matching: two cells missing in one row or column give distance only two. A maximum matching gives the stated optimum, as pairs differing in both coordinates already disagree on four margin masks. At distance four every same-row or same-column pair requires all four of its possible distinguishing masks, which forces all masks. The same pairs show distance five is impossible. This is finite observation geometry and does not identify the specific Lean rotation.

```js
function pop(x){let c=0;for(;x;x&=x-1)c++;return c;}
function calc(m,n){
 const N=m*n,M=m+n+N; const C=[];
 for(let i=0;i<m;i++)for(let j=0;j<n;j++)C.push((1<<i)|(1<<(m+j))|(1<<(m+n+i*n+j)));
 const dif=[];for(let i=0;i<N;i++)for(let j=0;j<i;j++)dif.push(C[i]^C[j]);
 let H=Array(5).fill(Infinity),A=Array(5).fill(0);
 for(let B=1;B<1<<M;B++){
  let k=pop(B),d=5;for(const c of dif){d=Math.min(d,pop(c&B));if(!d)break;}
  for(let t=1;t<=d;t++){if(k<H[t]){H[t]=k;A[t]=0;}if(k===H[t])A[t]++;}
 }
 return [H.slice(1),A.slice(1)];
}
const [h,c]=calc(3,4);
if(h.join()!=="5,7,16,19"||c[2]!==24||c[3]!==1)throw Error("mod-6 census");

```
