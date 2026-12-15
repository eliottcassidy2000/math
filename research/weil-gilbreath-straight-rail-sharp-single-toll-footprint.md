# Exact single-toll footprint on a dyadic straight sibling rail

The [straight-rail theorem](https://github.com/eliottcassidy2000/math/blob/ec49583318dd34f3f62e55ba406bb834da90b622/research/gilbreath-straight-rail-exact-sierpinski-odd-mass.md) identifies the footprint of an odd toll at index k in a straight sibling triangle of width R:
```
W_R(k) = #{(j,u): j≤k, u≤R−1−k, j&u=0}.
```
It bounded this by 3^m at R=2^m. The exact maximum, with all maximizing toll positions, is
```
W*_m = 3^m − Σ_{i=0}^{m−1} 3^(m−1−i) 2^floor(i/2).
```
The maximizers are exactly those with every consecutive **disjoint pair of most-significant bits** equal to 01 or 10 (an unpaired final bit can be either value). In particular the leading constant is 3/7, not 1: W*_m=(3/7)3^m+O(2^(m/2)). Even a prescribed dyadic location band has an exact best constant by the prefix rule below.

## Disjoint overflows and optimal bit order

Among all 3^m disjoint pairs, the events j>k and u>2^m−1−k cannot both occur; otherwise j+u is larger than 2^m−1, contradicting j&u=0. A j-overflow at bit position t requires a zero bit of k, equality of the higher bits of j and k, and j_t=1. At higher positions every zero of k leaves two choices for u and every one just one. The low positions contribute 3^t. For u-overflows the corresponding favorable bit is a one and the higher count is the higher ones of k, since its bound is the bitwise complement. Hence if the bits of k are read high to low, the subtracted total is a weighted sum: at each bit take 2^a where a is the number of previous bits of the same kind, with weights 3^(m−1),…,1.

The factors come from two identical increasing lists 1,2,4,…, one for each bit kind: taking a bit consumes the current first factor of that list. At a fixed chosen multiset the cheapest order places smaller factors at larger weights, strictly unless tied. Also the t-th smallest selected factor is at least the t-th smallest of the union of the two lists. Taking from the currently smaller head realizes this simultaneous minimum. Therefore the factor sequence is exactly 1,1,2,2,4,4,… at every maximum; that sequence requires and is realized by the paired-bit rule. Summing the geometric series after division by 3^m gives the limiting factor 1−4/7=3/7.

If a prefix specifies a dyadic location interval, pay its exact overflow cost and use the same merge rule for the remaining positions, now starting the two lists at 2^(number of prefix zeros) and 2^(number of prefix ones). This proves the exact maximum footprint for every such interval without assuming the toll can be repositioned.

## What changes for a prime-wall argument

For s odd tolls in the straight run, XOR cancellation can only reduce the total from the sum of their individual footprints. Thus a verified floor M_odd of odd cells **inside that same sibling triangle** costs at least ceil(M_odd/W*_m) odd tolls and at least that much integer height loss. For prescribed locations one can sum the sharp interval-specific factors instead of giving each toll the global maximum. This improves the local constant by asymptotically 7/3. The [bent-route hostile controls](https://github.com/eliottcassidy2000/math/blob/10e328c2c56e1f57e0ae2b0b769d48bf845b38a7/research/gilbreath-high-survivor-wheel-admissible-quadratic-mass.md) still prevent applying the bound to the surrounding collar. We do not yet place the actual-prime rank witnesses inside an obligatory straight run or supply a uniform prime-gap upper bound.

## Replay (all positions through 14 binary levels)

```js
function W(m,k){let b=0,c=0,d=0;for(let i=m-1;i>=0;i--){if((k>>i)&1){d=3*d+2*c;b=2*b+1;}else{d=3*d+2*b;c=2*c+1;}}return 1+b+c+d;}
for(let m=1;m<=14;m++){
 const want=3**m-Array.from({length:m},(_,i)=>3**(m-1-i)*2**Math.floor(i/2)).reduce((a,b)=>a+b,0);
 for(let k=0;k<1<<m;k++){
   let paired=true;for(let t=m-1;t>=1;t-=2)if((k>>t&1)===(k>>(t-1)&1))paired=false;
   const v=W(m,k); if(v>want||(v===want)!==paired)throw Error([m,k,v,want]);
 }
}
```
