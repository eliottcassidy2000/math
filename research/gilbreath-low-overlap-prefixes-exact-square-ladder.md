# The low-overlap prefix ratios form an exact square ladder

The [one-extra-address prefix at 3617](https://github.com/eliottcassidy2000/math/blob/5420d14d4168bdfce7371c26334f8766dbb0a988/research/gilbreath-one-extra-hole-prefix-forces-full-tiling-rigidity.md) controls how many defects may survive after restoring the final full tile. Which other prefix ratios keep that same defect budget small?

Use dyadic width b=2k≥8, the common alternating/full prefix on letters 1,5, and normalize the scale K to one. Consider the residues of all prefix positions and count how many lie **outside the last full block's b+1 positions**. Assume f=c+5 is nonzero (the full block is not stationary). Over the rationals, and over every prime p>11b², the complete list of ratios with fewer than k extra addresses is:
```
 c = −1/2                              : 1 extra
 c = −(r+1)/(2r+1), r≥0, (3r+2)²≤k   : k+r−floor((k+r)/(9r+4)) extras.
```
Thus the smallest nondegenerate budget is 3k/4 at c=−1, and the other small budgets start only at the named square thresholds 25,64,121,…. At width eight, outside a small finite exception list, the only budgets below four are **one extra at −1/2 and three extras at −1**. In particular at 3617 there is no intermediate two-extra prefix to use as a moment-test control. This classifies the prefix; it does not assert uniqueness of a minimum cover at every ratio in the ladder.

Here rational ratios describe address coincidences, not physical gaps of negative size. At a specified prime the corresponding ratio can be lifted to positive even physical parameters with both local hit conditions, using CRT and a unit scale. The result itself only counts the wheel offsets.

## Normalize at the entry to the full block

Shift the seam joining the first two blocks to zero and divide offsets by f=c+5. The full block becomes the consecutive set [0,2k]. Put z=(2c+1)/(c+5) and d=(c+1)/(c+5)=(4z+1)/9. The earlier even and odd positions give
```
{-iz : 0≤i≤k},          {-iz+d : 1≤i≤k}.
```
These are two progressions in one chart. At z=0 the even lane is just 0, and the odd lane just 1/9; c=−1/2 and exactly one point is outside. At z>0 all k nonzero even positions lie below the full tile, so a saving is impossible.

Now let z<0. If z has denominator q≥2 in lowest terms, and the two lanes do not intersect, the even noninteger count is k−floor(k/q). The odd lane has at most ceil(k/q) integer points because it has the same reduced step denominator. The two noninteger counts therefore sum to at least k, ruling out a small budget. If z is a negative integer and d is not integral, the odd lane alone provides k extra points. If both are integral, then z≡2 mod 9 and hence z≤−7. The two lanes are disjoint because d/z is strictly between zero and one. At most floor(2k/|z|) nonzero even positions and at most floor(2k/|z|+4/9) odd positions can fall in [0,2k]. The sum is below k for k≥4, so this case cannot save either.

Consequently a nonzero negative z giving fewer than k extras must make the two lanes intersect. This requires d/z an integer. Since d/z=4/9+1/(9z)<4/9, write d/z=−r with r≥0. This gives z=−1/(9r+4) and c=−(r+1)/(2r+1). In units of 1/(9r+4), the two progressions are the integer intervals [0,k] and [r+1,r+k]. If r>k, at most one nonzero position from the second interval can be integral in the original chart and none from the first, so at least k are outside the full tile. If r≤k the intervals unite to [0,k+r]; every integral position there is within the full tile. There are exactly k+r−floor((k+r)/(9r+4)) extra positions. The strict test that this be below k is floor((k+r)/(9r+4))≥r+1, equivalently k≥(3r+2)². This gives the exact ladder and its ordering.

## Lifting a modular collision pattern

Before normalization every offset has the form i c+t_i, 0≤i≤2b, with t_i increasing from 0 to 11b/2. An equality of two positions imposes α c+β=0 with 1≤α≤2b and 0≤β≤11b/2, by taking the later slot minus the earlier slot. A wheel with fewer than k extra points must have some equality. At p>11b² it gives a rational representative c₀=−β/α for the prefix ratio. Any further equality of positions has determinant αβ'−βα' of absolute value at most 11b² (both products are nonnegative), so that equality holds modulo p exactly when it holds over the rationals at c₀. This retains the entire coincidence partition, including which positions are in the old tile. The same argument proves the listed rational ratios have no additional collisions at these primes.

## Width-eight exceptions and replay

For p>17, the only additional ratios with fewer than four extra addresses occur at 19,23,29,31,37,41,43,47,61. Notably p=29, c=19 gives **one** extra address, the only extra instance of that budget beyond c=−1/2 in this range. The complete short table and checks at larger widths are below.

```js
function prime(p){for(let i=2;i*i<=p;i++)if(p%i===0)return false;return p>1;}
function mod(x,p){return (x%p+p)%p;}
function count(b,c,p){
 let x=0;const V=new Set([0]);
 for(let i=0;i<2*b;i++){x=mod(x+c+(i<b?(i%2?0:1):5),p);V.add(x);}
 return V.size-(b+1);
}
function inv(y,p){let n=p-2,x=1;while(n){if(n&1)x=x*y%p;y=y*y%p;n>>=1;}return x;}
const exceptions=[];
for(let p=19;p<=704;p+=2)if(prime(p)){
 let row=[];
 for(let c=0;c<p;c++)if(c!==p-5&&c!==p-1&&c!==(p-1)/2){
  const k=count(8,c,p);if(k<4)row.push([c,k]);
 }
 if(row.length)exceptions.push([p,row]);
}
if(JSON.stringify(exceptions)!==JSON.stringify([[19,[[0,2],[2,2],[6,3],[7,2],[12,3],[17,2]]],[23,[[0,3],[15,2]]],[29,[[0,3],[19,1]]],[31,[[0,3]]],[37,[[0,3],[12,3],[24,3]]],[41,[[0,3]]],[43,[[0,3],[8,2],[14,3]]],[47,[[9,2]]],[61,[[43,3]]]]))throw Error(JSON.stringify(exceptions));
for(let b=8;b<=64;b*=2){
 let p=11*b*b+1;while(!prime(p))p++;
 let wanted=new Map([[(p-1)/2,1]]);
 for(let r=0;(3*r+2)**2<=b/2;r++){
  wanted.set(mod(-(r+1)*inv(2*r+1,p),p),b/2+r-Math.floor((b/2+r)/(9*r+4)));
 }
 for(let c=0;c<p;c++)if(c!==p-5){
  const n=count(b,c,p);
  if(n<b/2&&wanted.get(c)!==n||wanted.has(c)&&wanted.get(c)!==n)throw Error([b,p,c,n]);
 }
}
```

This uses the named prefix offset partition, not just its character buckets. No consecutive-prime realization is inferred.
