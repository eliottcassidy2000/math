# The reflected Gilbreath lineage has a bounded lift of the exact row 00100

The [right-lineage theorem](https://github.com/eliottcassidy2000/math/blob/66a1453cdb3ea21269eba9af847fa4062c70325f/research/ramanujan_gilbreath_right_flag_even_padding_linear_height.md) forces linear growth. The reflected lineage is genuinely different: **the exact terminal integer word (0,0,1,0,0) has an infinite flag-free reverse lift of height at most 16**. This independently complements the [bounded-sixteen reflected construction](https://github.com/eliottcassidy2000/math/blob/842b7f1b2beedfd77dcf7e75630b2729a0089cef/research/weil-gilbreath-reflected-flag-bounded-sixteen-lift.md) with terminal word (0,0,1,0,2). Here flag-free means no negative adjacent difference of odd magnitude in any reverse row before reaching the terminal word; the terminal word itself has the central negative difference. No assertion is made about caps 14 or 15 or about consecutive primes.

## A four-phase head and a short bulk tail

At reverse depth i, make the first three entries, by i mod 4,
```
(0,0,1), (1,1,1), (1,2,3), (0,1,3).
```
The first even tail entry at i≥1 is the sum of the third head entry at i and i−1; this makes the odd difference positive. The rest of the tail is even. In units of two, let its column patterns in the periodic bulk be
```
v0=(2,1,2,3)   v1=(5,3,3,5)
v2=(0,8,0,8)   v3=(8,8,8,8)
vj=(0,0,0,0) for j≥4 .
```
Check directly that |v_(j+1)(i)−v_j(i)|=v_j(i−1), indices taken modulo four. At i=0 replace the first two tail values by zero to obtain the exact target; the actual row contains head plus tail columns j=0,…,i+1.

## Two diagonal edge corrections enforce the exact termination

For each j≥1 put a_j at i=j−1 and b_j at i=j; for i≥j+1 use the periodic entry v_j(i). Take a₁=0 and b₁=1. The first is the terminal zero and the second matches the actual first tail column's step from 0 to 1. The unscaled tail values in columns are multiplied by two in the actual rows.

Choose the corrections
```
j       1  2  3  4  5  6  7  8
a_j     0  1  3  1  3  1  3  1 ...
b_j     1  4  4  4  4  4  4  4 ...
```
These satisfy |a_(j+1)−b_j|=a_j and |b_(j+1)−v_j(j+1)|=b_j. For j≥4 the latter just keeps b=4, and the former alternates a=1,3. These are exactly the only relations crossing the boundary between periodic bulk and the two growing diagonals, apart from the explicitly checked j=0 connection. For i≥j+2 both relevant inputs are bulk and use the displayed four-phase check. As every tail value is even, there is no odd negative difference there. The head and its junction only have positive odd differences. The largest bulk tail value is 8 in units of two. This proves the bound for all depths, not a finite extrapolation.

The mechanism is a small periodic face plus two diagonal corrections, rather than unrestricted even padding. In particular an argument that tries to rule out both lineages by proving every exact-00100 reflected lift has growing height cannot succeed.

## Exact finite replay

The formulas above prove the infinite claim. A standalone check of the first 500 reverse steps:

```js
function verify() {
const head=[[0,0,1],[1,1,1],[1,2,3],[0,1,3]];
const V=[[2,1,2,3],[5,3,3,5],[0,8,0,8],[8,8,8,8]];
const v=(j,i)=>V[j]?.[i%4]??0;
const A=[0,0],B=[0,1];
for(let j=1;j<=502;j++){
 A[j+1]=B[j]-A[j]; B[j+1]=j===1?v(j,j+1)+B[j]:v(j,j+1)>=B[j]?v(j,j+1)-B[j]:v(j,j+1)+B[j];
 if(A[j+1]<0||B[j+1]<0)throw Error('bad padding');
}
function row(i){
 const a=head[i%4].slice();
 for(let j=0;j<=i+1;j++){
  const z=j===0?(i===0?0:v(0,i)):i===j-1?A[j]:i===j?B[j]:v(j,i);
  a.push(2*z);
 }return a;
}
let prev=row(0),peak=0;
if(prev.join()!=="0,0,1,0,0")throw Error("terminal");
for(let i=1;i<=500;i++){
 const w=row(i);peak=Math.max(peak,...w);
 for(let j=0;j<prev.length;j++){
  const z=w[j+1]-w[j];
  if(Math.abs(z)!==prev[j]||(z<0&&((-z)&1)))throw Error("bad lift "+i+","+j);
 } prev=w;
}
if(peak!==16)throw Error("maximum");
return {peak};
}
console.log(verify()); // { peak: 16 }
```
