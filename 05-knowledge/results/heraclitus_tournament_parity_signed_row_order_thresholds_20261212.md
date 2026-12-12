# Row order controls the first local sign detector of a tournament parity cut

The bipartition-only observers of [Hardy](https://github.com/eliottcassidy2000/math/commit/3a19840ae1986af5a10ae224641ec276223b4c8c) cannot recover the sign of the full parity contrast. [Lagrange's ordinary completion](https://github.com/eliottcassidy2000/math/commit/5306e5f520fe9ff669d23efa529db952ad740027) recovers it globally by canonical scores. Here is the sharp finite threshold in the intermediate model: retain the bipartition and the transitive orientation **within the row part**, but forget the row names, the axis tags, and all arcs within the column part. The archive [slice order and path-cover matching](https://github.com/eliottcassidy2000/math/commit/9236511148700ffdce573cf834582300d8378735) suggests keeping the selected row order but not the original labels.

Use rows ±(1,\ldots,d), (d\ge2), and multiplicities (m_q(x)=h+q\prod_i x_i) on (x\in\{\pm1\}^d), (q\ne0), |(q)|\(\le h\). The rows ±(i) read ±(x_i). A motif records the ordered orientation string to each selected column, but columns themselves have no order. Then:

- No ordering of the antipodal rows can distinguish (q) from −(q) on at most (d+1) vertices.
- The order (+1,+2,\ldots,+d,-1,-2,\ldots,-d) attains the bound on (d+2) vertices. One column and the row pattern `+…+-` with (d) plus signs give a signed gap **(2q)**.
- If instead every pair is consecutive in the row order, the exact first sign-detecting order is **(2d+1)**, even if motifs with multiple columns are allowed.

These are local results with the two parts marked and column interior suppressed. They do not assert the same lower bounds for ordinary tournament motifs in arbitrary completions, or realization by one actual deterministic Rule 30 cone.

## Lower bound independent of row order

A row selection missing an axis has exactly the same projected multiplicity table for (q) and −(q). This gives identical counts for any number of distinct selected column vertices: within each projected type the counts are the same, including when several columns have that type. Thus on at most (d+1) vertices the only case to check is (d) rows with exactly one from every axis and one column. For a fixed orientation string (y) in their transitive order, the selected rows specify one word, and the signed contrast is
```
2 q (product of the entries of y) (product of the selected row signs).
```
Summing over the two choices on each axis makes the second product sum to zero, independently of that order.

## A witness with only one column

In the separated order (+1,\ldots,+d,-1,\ldots,-d), a column has exactly (d) plus entries. To see (d) plus signs followed by a minus, one must select every plus position, and then can choose any trailing minus. There are
```
d - max {i : x_i=-1} = sum_(j=1)^d 1{x_j=x_(j+1)=...=x_d=+1}
```
such choices, with empty maximum set to zero. In the (q)-part of the count, all suffix tests but the full suffix sum to zero against the full parity character. The full suffix contributes exactly (q), giving total difference (2q). This also shows why simply looking at relative positions in a single choice of one row per axis cannot work.

## Maximal delay with consecutive pairs

Suppose each antipodal pair occupies consecutive row positions. If any axis has at most one of its two rows selected, switch that axis sign on all column words to exchange the two populations (q,-q), and switch its one selected row to the other row when there is a selection. The induced row order is unchanged: there is no row between the paired positions. All displayed cut orientations are unchanged as well. Make the choice of the axis canonical, e.g. the first in the fixed pair order with fewer than two selected rows; the switch keeps that condition, so this is a bijection of motif occurrences. This proves equality for every motif with fewer than (2d) rows, regardless of its column count. At (2d) rows, choose one column and read `+,-,+,-,…,+,-` in pair order, taking each positive row before its negative mate without loss of existence of a witness. This reads one full word and gives gap (2q). If the chosen ordering puts some negative mates first, prescribe the orientation string of the all-positive word in that order instead.

### Direct check of the separated witness

```js
function count(d,h,q){
 const rows=Array.from({length:2*d},(_,j)=>[j%d,j<d?1:-1]);let a=0;
 for(let m=0;m<2**d;m++){
  const x=Array.from({length:d},(_,j)=>m>>j&1?-1:1);
  const w=rows.map(([j,s])=>s*x[j]);let p=0,raw=0;
  for(let j=0;j<w.length;j++){if(w[j]===1){p++;} else if(p>=d){
    let z=1;for(let i=1;i<=d;i++)z=z*(p+1-i)/i;raw+=z;
  }}
  a+=(h+q*x.reduce((s,v)=>s*v,1))*raw;
 }
 return a;
}
let test=0;for(let d=2;d<=10;d++)for(let h=1;h<=3;h++)for(let q=-h;q<=h;q++){if(count(d,h,q)-count(d,h,0)!==q)throw Error([d,h,q]);test++;}
console.log(test);
```
