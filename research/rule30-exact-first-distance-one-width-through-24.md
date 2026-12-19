# Exact first width of a distance-one Rule 30 image through depth 24

The [finite-image distance-one construction](https://github.com/eliottcassidy2000/math/blob/1d3bbbc3e89a6b8799daf3d44fe5c44f17146220/research/rule30-systematic-finite-image-code-minimum-distance-one.md) gives an asymptotic sufficient width. Here are the sharp seed widths at depths 1 through 24:
```
3, 5, 6, 7, 8, 9, 10, 11, 10, 11, 12, 10, 10, 14, 13, 11, 14, 14, 14, 13, 11, 15, 15, 15
```
In particular the least width decreases from 12 at depth 11 to 10 at depth 12, and from 14 at depth 17 to 11 at depth 21 (the latter is not a consecutive-depth comparison). No monotonicity in depth is valid. Once a width works at a given depth, extend both seeds with a new common endpoint separated from the old support by more than 2t to obtain all sufficiently larger widths. The table does not assert that every intermediate width works.

## Exact replay

Normalize the seed to positions 0 through w−1 with both endpoints 1. Enumerate its w−2 free bits. In coordinates shifted to hold the left support edge fixed, one update is `(x<<2) XOR ((x<<1) OR x)` (BigInt). For every image look up all its single interior bit flips among the same width's images. Endpoints cannot flip because they are both always 1. Trying widths in increasing order certifies the minimum; width one has only one image. The result is an exact finite census, not an estimate for the single-seed center.

```js
const expected=[[1,3,3,0,1],[2,5,6,1,2],[3,6,7,0,1],[4,7,12,0,10],[5,8,15,7,31],[6,9,18,17,42],[7,10,18,2,10],[8,11,23,10,73],[9,10,22,38,42],[10,11,22,1,2],[11,12,32,189,765],[12,10,32,73,210],[13,10,34,73,210],[14,14,33,138,146],[15,13,41,420,1465],[16,11,37,33,50],[17,14,45,2092,3564],[18,14,41,386,410],[19,14,46,567,655],[20,13,47,1725,1765],[21,11,47,33,50],[22,15,50,1606,1642],[23,15,58,369,2458],[24,15,60,369,2458]];
for(const [t,W] of expected){
 let witness;
 for(let w=2;w<=W&&!witness;w++){
  const n=w+2*t,M=1<<(w-2),A=new Map;
  for(let u=0;u<M;u++){
   let x=(1n<<BigInt(w-1))|BigInt(2*u+1);
   for(let s=0;s<t;s++)x=(x<<2n)^((x<<1n)|x);
   A.set(x,u);
  }
  if(A.size!==M)throw Error("noninjective");
  for(const [x,u] of A){
   for(let j=1;j<n-1;j++){const y=x^(1n<<BigInt(j));if(A.has(y)){witness=[t,w,j,u,A.get(y)];break;}}
   if(witness)break;
  }
 }
 if(String(witness)!==String(expected[t-1]))throw Error(witness);
}
```
