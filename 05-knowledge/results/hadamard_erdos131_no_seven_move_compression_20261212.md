# Erdős #131: seven moves cannot compress essential factors

Companion to [the determinant bound](hadamard_erdos131_marked_crt_witness_matrix_20261212.md) and [Shannon's ten-factor, nine-move circuit](shannon_erdos131_ten_essential_primes_nine_moves_20261212.md). For the local question of more essential prime factors than physical moves, the minimum is now **8 or 9**, not 7–9. This does not change the global extremal exponent.

Suppose there are more essential factors than moves, with k≤7 moves. Pick a rational circuit of distinct binary witness columns. If its rank is d, there are d+1 columns. On d independent rows the absolute circuit coefficients may be taken to be deleted-column minors. Each coefficient is nonzero and divisible by its column's marked prime (the Cramer relation in the earlier note). For d≤6 the floors of the 0/1 Hadamard bounds are 1,1,2,3,6,14. Each range contains fewer than d+1 primes. Thus only d=7 needs a search.

Write the absolute coefficients c_i>0, i=1,…,8. The bound is 32. They must admit eight distinct assigned primes each dividing its own coefficient. There are exactly 472,864 possibilities when listed in order of assigned prime, or 359,888 absolute multisets. Signs can be eliminated entirely. A putative signed kernel vector fixes its signs by choosing one subset B of the eight positions to be negative. After flipping binary coordinates in B, the binary rows orthogonal to it become exactly the subsets of positive weight c(B). Given any subset B in that weight bucket, XOR by B sends the bucket back to binary rows containing the zero row. Their rank equals the affine dimension of the bucket, since the XOR here is a fixed affine reflection. Therefore any signed rank-seven circuit requires a weight bucket of affine dimension seven and at least eight members. Complementation lets us test only buckets at or below half the total weight.

The exact replay checks 29,007 buckets large enough to need the rank test. It finds none of dimension seven. Rank modulo 101 detects rank seven without a floating-point issue: every relevant 7×7 0/1 determinant has absolute value at most 32.

```js
function first7(){
 const P=[2,3,5,7,11,13,17,19,23,29,31], n=8, c=new Int32Array(n), pp=new Int32Array(n), cnt=new Int16Array(257), s=new Int16Array(256), pivot=new Int32Array(n*n), row=new Int32Array(n), p=101;
 const inv=Int32Array.from({length:p},(_,i)=>{for(let j=1;j<p;j++)if(i*j%p===1)return j;return 0});
 const bit=Int8Array.from({length:256},(_,i)=>i===0?0:31-Math.clz32(i&(-i)));
 const seen=new Set();let cases=0,ranktests=0,ans;
 function setRank(t){
   pivot.fill(0);let rank=0,base=-1;
   for(let k=0;k<256;k++)if(s[k]===t){
     if(base<0){base=k;continue}const a=base^k;
     for(let j=0;j<n;j++)row[j]=a>>j&1;
     for(let j=0;j<n;j++)if(row[j]){if(pivot[j*n+j]===0){const m=inv[row[j]];for(let z=j;z<n;z++)pivot[j*n+z]=row[z]*m%p;if(++rank===7)return base;break}const m=row[j];for(let z=j;z<n;z++)row[z]=(row[z]-m*pivot[j*n+z]+p*p)%p;}
   }return -1;
 }
 function walk(pos,j0){
  if(pos===n){
    cases++;
    const key=Array.from(c).sort((a,b)=>a-b).join();if(seen.has(key))return;seen.add(key);
    cnt.fill(0);cnt[0]=1;for(let i=1;i<256;i++){s[i]=s[i&(i-1)]+c[bit[i]];cnt[s[i]]++}
    for(let t=0;t<=s[255]/2;t++)if(cnt[t]>=8){
      ranktests++;const base=setRank(t);
      if(base>=0){ans={c:Array.from(c),pp:Array.from(pp),t,base,solutions:Array.from(s,(x,i)=>x===t?i^base:-1).filter(x=>x>=0)};return true;}
    }return false;
  }
  for(let j=j0;j<=P.length-(n-pos);j++){pp[pos]=P[j];for(let a=P[j];a<=32;a+=P[j]){c[pos]=a;if(walk(pos+1,j+1))return true}}return false;
 }
 walk(0,0);return {cases,distinct:seen.size,ranktests,ans};
}
console.log(first7());
```

## Coprime gluing preserves prescribed height and physical savings

If A_i is non-dividing with marked largest element M_i and the M_i are pairwise coprime, take M=∏M_i and all moves (M/M_i)b for b∈A_i\{M_i}. Together with M they form a non-dividing set at height exactly M. To test division at a pivot, any selected moves in a different block fail its full M_i modulus, since the other blocks contribute zero mod M_i after multiplying by a unit. If only moves in the pivot's own block are selected, divide by its scaling factor and use the original local test. At M, a nonempty block already prevents return. If each M_i is essential, so is M: for M/p choose the witness in its unique block. Conversely every witness at M/p uses only that block. At an arbitrary divisor of M the zero-mask families are direct products of the local zero-mask families, keeping the empty mask separately. Thus rebracketing is literal coherent gluing and does not consume height or moves.

In particular Shannon's exact-height example can be glued with any coprime packet covered by [the height construction](hadamard_erdos131_height_sharp_essential_pivot_20261212.md), preserving its one-move saving. The seven-move exclusion shows a single local compression packet cannot do better at seven or below, regardless of how much height it is given.
