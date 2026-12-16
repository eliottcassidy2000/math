# The border runs cut the Pascal-mask prime-wheel threshold

For the [dyadic Pascal-mask first-hit lift](https://github.com/eliottcassidy2000/math/blob/09b5b97dfb87bc760fac189bfaf5dc515525a6ba/research/fermat-gilbreath-dyadic-submask-first-hit-and-two-block-prime-wheel.md), two blocks with letters distinct modulo the odd prime p cannot both avoid a zero cumulative address unless p divides the filler C, as soon as
```text
b > max(4(p−2), max[2u(p−u) : u a power of two, 1≤u≤p−2]).
```
Here b is the dyadic width. In particular **b>(p²−1)/2 and b>4(p−2) suffice**, compared with the previous bound of a power of two at least 2(p−1) times p−1. Starting residues for the two blocks may still be independent. This is a uniform obstruction to generating actual prime blocks by this lift; it makes no assertion that Gilbreath is proved.

## The border and the phase must be counted together

The positive gaps are C on unmarked cells and C+Ka on marked cells of a block with letter a. Suppose p does not divide C. A linear run of p−1 filler gaps is already fatal. If the mask has no missing binary digit, it consists entirely of ones. For the two letters the constant increments cannot both vanish modulo p, so legality forces b≤p−2 in this case.

Otherwise let u be the largest missing power of two in the Pascal support, and H=2u. The higher bits are all free, so the block is exactly N=b/H repeats of the H-column pattern; this uses nonwrapping j. In one period write f₀=f mod H for the last unshifted mark. The prefix and suffix filler together have length L=H−1−f₀≥u. At N=1, each of these two runs has length at most p−2 and b=2u≤4(p−2).

Now N≥2. Between consecutive periods there are N−1 full border runs of length L. They immediately force L≤p−2. Each such run gives L+1 consecutive residues with step C, and their starting addresses are translated successively by the period sum T(a)=HC+2^d Ka, where d counts free positions below H. At least one of the two letters has T(a)≠0 mod p: subtract the two equations, if both vanished, to force K then C to vanish. In that particular block, if a nonempty proper set is united with its translate by T(a), it grows by at least one, because a nonzero element generates the additive group of F_p. Thus the union of the N−1 border-run address sets contains at least min(p,L+N−1) residues. A legal block misses at least zero, so
```text
L+N−1 ≤ p−1,  hence  N ≤ p−L ≤ p−u.
```
This proves the bound. The sharper mask-specific obstruction is N>p−L. It counts an expanding intermediate address set, not just period endpoints. The latter only gave N≤p−1. This is the same finite-additive distinction as retaining the physical intermediate read along a marked residue tree: knowing the return phase does not describe which addresses have already been exposed.

For example, the legal b ceiling with p=5 is 12 (so b=16 already forces p|C, rather than b=32); with p=11 it is 56 (b=64 rather than b=512). These are sufficient cutoffs, not claims that all maxima are attained. At p=3 it reproduces b=8 as the first obstructed dyadic width. If there are at least p−1 marked cells, the same argument as in the source then forces p|K: on the unit source letter, successive marks would otherwise take every residue. Thus, for the concrete letters 1 and 3, C is divisible by the product of all odd primes simultaneously below the new threshold, and a dense mask incurs the same primorial in K. Gap parity is separate from this odd-prime obstruction. Neither divisibility alone rules out genuine prime gaps of arbitrarily large height.

The [residue-tree atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) separates knowing the period from knowing the physical reads; here the new cost is the contiguous border interval carried into every period.

## Exact cutoff for small primes

Normalize C=1 modulo p, since C is a unit and scaling the cumulative addresses permutes residues. For each mask test each mark increment K; a start exists exactly when the cumulative address set, including the initial zero, is not all of F_p. For letters 1 and 3, intersect the viable increment set with its pullback under K↦3K. For unspecified distinct letters, zero increment is allowed for both if the filler-only block is already legal; otherwise there must be at least two viable increments, since K is a unit in this case. Enumerate the dyadic widths through the cutoff proved above. The first excluded dyadic widths (and no later widths are legal) are:

| p | arbitrary distinct letters | fixed letters 1 and 3 |
| --: | --: | --: |
|3|4|2|
|5|16|16|
|7|32|16|
|11|64|32|
|13|64|64|
|17|128|128|
|19|128|128|

For p=3 and letters 1 and 3 the earlier b=8 statement was sufficient, not sharp: the letter 3 itself gives only filler increments modulo 3, so b≥2 is already impossible. At p=7 and 11 some choices of two distinct source residues survive one more dyadic width than the specific pair 1 and 3.

```js
function scan(p,b){
 let count=0,nmax=null,n6=0;
 for(let f=0;f<b;f++)for(let j=0;j+f<b;j++){
  let good=0;
  for(let K=0;K<p;K++){
   let x=0,S=1;for(let i=0;i<b;i++){let z=i-j; x=(x+1+(z>=0&&(z&~f)===0?K:0))%p;S|=1<<x;if(S===(1<<p)-1)break;}
   if(S!==(1<<p)-1)good|=1<<K;
  }
  if((good&(good-1))!==0||(good&1)){count++;nmax=[f,j,good];}
  if(Array.from({length:p},(_,K)=>K).some(K=>(good>>K&1)&&(good>>(3*K%p)&1)))n6++;
 }return [count,n6,nmax];
}
for(const [p,x,y] of [[3,4,2],[5,16,16],[7,32,16],[11,64,32],[13,64,64],[17,128,128],[19,128,128]]){
 const cap=Math.max(4*(p-2),...Array.from({length:p-2},(_,i)=>i+1).filter(u=>(u&(u-1))===0).map(u=>2*u*(p-u)));
 for(let b=2;b<=cap;b*=2){const [n,m]=scan(p,b);if(Boolean(n)!==(b<x)||Boolean(m)!==(b<y))throw Error("cutoff");}
}
```
