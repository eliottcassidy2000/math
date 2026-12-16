# Sharing interval pools across a strip of adjacent apices

This generalizes the [two-apex bank](https://github.com/eliottcassidy2000/math/blob/bede9baa80f33dd050d7ebd7c4447c6f371731c1/research/gilbreath-pascal-overlap-pooling-next-digit.md) and the [prefix-graph modulus theorem](https://github.com/eliottcassidy2000/math/blob/10631edaa662950c48602951731663908c69ad2b/research/gilbreath-optimal-contiguous-pools-for-pascal-overlap.md). We read k adjacent bulk apices mod four at depth 2^r, with the seed contribution supplied. Interval queries read minimum-parity registers in one physical row, independently of other rows. Physical prime parity may reduce the budget further. Nothing here bounds the actual apex heights.

For a residual Pascal row with exponent n−1, differentiation of the coefficient word at prefix endpoints makes the n-th Pascal word G_n(x)=(1+x)^n mod two. Each prefix site has a binary charge vector consisting of a sliding k-window of that word (padded outside its support). In the prefix graph every component must have vector sum zero. If V is the number of nonzero charge sites, the optimum is V minus the maximum count of zero-sum groups, even adaptively on the all-zero transcript.

Pair equal charge labels first, without losing optimality: if an equal pair belongs to different groups their other members can merge, and otherwise the pair can be split out. The remaining set has at most 2^k−1 distinct labels and XOR zero. The exact remaining cost is its size minus its maximum zero-sum partition count, found by enumerating zero-XOR submasks. Thus the per-row optimum equals V/2 plus a nonnegative error at most (2^k−1)/2. For three simultaneous targets, the possible leftover sizes are 0,3,4,7; the respective group counts are 0,1,1,2 (the seven split into a Fano line and its complement).

## Fractal leading coefficient for any fixed width

Let S_n be the nonzero support of G_n, A_k(n)=|S_n+[0,k−1]| and A_0=0. The active endpoint count V is exactly A_k(n). Dilation and the low binary digit give
```
A_(2h)(2m)   = 2 A_h(m)
A_(2h+1)(2m) = A_h(m)+A_(h+1)(m)
A_k(2m+1)    = A_(k+1)(2m).
```
The first two equalities count even and odd addresses separately; the third uses S_(2m+1)=2S_m+{0,1}. Set C_k(r)=∑_(0≤n<2^r) A_k(n). These recurrences imply C_1(r)=3^r and C_2(r)=(3^(r+1)+1)/2, and then for fixed k, by induction,
```
C_k(r)=c_k 3^r+O_k(1),     c_1=1, c_2=3/2,
c_(2h)=(3c_h+c_(h+1))/3,
c_(2h+1)=(c_h+3c_(h+1))/3   (k≥3).
```
Using 1≤n≤2^r instead changes the sum by exactly k when 2^r≥k: the omitted support has one site and the new support comprises two separated sites. It follows that the joint optimum is **(c_k/2)3^r+O_k(2^r)**, with leading coefficients 11/12 for k=3 and 19/18 for k=4, against 3/2 and 2 when buying each target separately. For k=3,4 the exact depth-eight costs are 31 and 39; depth 64 costs 679 and 789.

There is sublinear width scaling in the leading coefficient: c_k is nondecreasing and c_(k+1)≤c_k+1 by the corresponding support bounds. Thus (4/3)c_k≤c_(2k)≤(4/3)c_k+1/3. Iterating and bounding between dyadic widths gives c_k asymptotic in order to k^log₂(4/3). This is a fixed-width-then-deep limit; the finite-depth error bound is not uniform in growing k.

## Exact finite replay for three and four

```js
function zeroSets(k){
 const len=1<<((1<<k)-1), X=new Uint8Array(len), Z=new Uint8Array(len);
 for(let c=1;c<len;c++){
   const b=c&-c; X[c]=X[c^b]^((31-Math.clz32(b))+1);
   if(X[c])continue;
   Z[c]=1;
   for(let u=(c-1)&c;u;u=(u-1)&c)
      if((u&b)&&!X[u]) Z[c]=Math.max(Z[c],Z[u]+Z[c^u]);
 }
 return Z;
}
for(const k of [3,4]){
 let G=1n,total=0;const Z=zeroSets(k),out=[];
 for(let n=1;n<=64;n++){
   G^=G<<1n; const h=new Uint16Array(1<<k);
   for(let j=0;j<n+k;j++){
     let w=0;for(let i=0;i<k;i++)if(j>=i&&(G>>BigInt(j-i)&1n))w|=1<<i;
     h[w]++;
   }
   let v=0,p=0,mask=0;
   for(let i=1;i<h.length;i++){v+=h[i];p+=h[i]>>1;if(h[i]&1)mask|=1<<(i-1);}
   total+=v-p-Z[mask];
   if(!(n&(n-1)))out.push(total);
 }
 const expected=k===3?[3,6,13,31,82,232,679]:[4,8,17,39,99,273,789];
 if(JSON.stringify(out)!==JSON.stringify(expected))throw Error({k,out});
}
```

## Uniform control when the strip width grows

The error term can be made polynomial in k rather than exponential. Pick a power of two q with k≤q<2k. By Lucas, for a fixed n each aligned q-block of G_n is either identically zero or a copy of the same length-q low-digit word; the high digits only decide whether that block is active. A sliding k-window meets at most two q-blocks. Its nonzero vector is determined by the starting offset modulo q and the two activity flags, not by the absolute row index. There are at most 3q<6k nonzero labels on that entire row. After canceling equal pairs the correction to V/2 is therefore O(k), not O(2^k). This follows from two Boolean flags at the block seam, even when the individual differences are not independent across actual folds.

The support sum has uniform error O(k²) for 1≤k≤2^r. To see this, let E_k(r)=C_k(r)−c_k3^r. Each width recurrence expresses E_k(r) using widths at most ceil((k+1)/2) at r−1, with coefficients summing to four. After at most ceil(log₂ k) steps the width is at most two (the map k↦ceil((k+1)/2) decreases all k≥3), where E₁=0 and E₂=1/2 exactly. Hence the stated bound. Replacing the n=0 term by n=2^r costs exactly k in this range.

For N=2^r and α=log₂(4/3) the optimal query count is therefore
```
(c_k/2) N^log₂(3) + O(kN),     1≤k≤N,    c_k=Θ(k^α).
```
Here the implied constant is absolute, and the relative error is O((k/N)^(1−α)). In particular **the leading fractal reuse law holds uniformly for any k=o(N)**, including widths that grow as a power of depth. At k=N the argument gives a quadratic scale but not an asymptotic constant. This remains an independent-register model and a residue target.
