# More exact nonlinear 64-word distances for the six-digit row-73 budget

In the [uniform translated-pair model](https://github.com/eliottcassidy2000/math/blob/921eaa588490ba42594ba45e12397ae9eeaf6871/research/heraclitus-gilbreath-row73-nonlinear-physical-digit-premium.md), an exact six-digit input bank exposes a 64-clique, so its nonlinear transmission minimum is the least length L(64,d) of a binary distance-d code on 64 words. This is not a guarantee against physical input faults.

For every q>=1 and s in {1,2,4,8,16}, the exact length at distance d=32q−s is

    L(64,32q−s) = 63q − 2s + 1.

For s in {2,4,8,16}, the neighboring distance immediately below is also exact:

    L(64,32q−s−1) = 63q − 2s.

Along with d=32q, this settles ten residues modulo 32: 0, 16, 15, 24, 23, 28, 27, 30, 29, 31. The lengths in increasing s at q=1 are 62,60,56,48,32 before puncturing.

## Counting lower bound and coordinate deletion

Each binary coordinate contributes at most 32*32 unordered disagreeing pairs. Counting against all (64 choose 2) pairs gives n>=ceil(63d/32), even for nonlinear encoding. For d=32q−s with 1<=s<=31, this is 63q−2s+1.

Take q repeated copies of the six-dimensional simplex: the coordinates are all nonzero vectors of F_2^6 in each copy and each message supplies its dot product with the listed vectors. Two distinct messages differ in weight 32 in every full copy. In one copy delete the nonzero part of a j-dimensional coordinate subspace with 2^(j−1)=s. This deletes 2s−1 coordinates and removes either zero disagreements (if the difference is orthogonal to the subspace) or exactly s. It attains the lower bound. For even distance D=32q−s, appending a parity bit to any code of distance D−1 raises its minimum distance to at least D, so L(64,D−1)>=L(64,D)−1. Puncturing one coordinate in the displayed optimal code gives equality.

More generally, for 1<=s<=31 and q>=popcount(s), use one simplex copy for each nonzero digit of s and sum those deletion blocks. This bounds the unknown classes by

    63q−2s+1 <= L(64,32q−s) <= 63q−2s+popcount(s).

The gap in this construction is never more than four reports. The upper bound alone does not settle the other residues.

## Direct replay on the 64 linear words

~~~js
function wt(x){let r=0;while(x){r^=1;x&=x-1}return r;}
for(let q=1;q<=4;q++)for(let j=1;j<=5;j++){
 const s=1<<(j-1),cols=[];
 for(let copy=0;copy<q;copy++)for(let c=1;c<64;c++)if(copy||c>=(1<<j))cols.push(c);
 const d=Math.min(...Array.from({length:63},(_,i)=>cols.reduce((a,c)=>a+wt((i+1)&c),0)));
 if(d!==32*q-s||cols.length!==63*q-2*s+1)throw Error("length/distance");
}
~~~
