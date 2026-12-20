# Three unequal runs need only six parity flips per 128-site phase

[Erdős's two-block calculation](https://github.com/eliottcassidy2000/math/blob/9187f6d4c46e1d40bb47d1d879abf515f08a8074/research/erdos-gilbreath-row110-unequal-block-endpoint-kernel.md) gives 32 changed sites per phase for two runs of distinct lengths. With **three** distinct lengths, just **six** sites suffice: take lengths 1,2,3, with one clear gap or more between any two runs. For k=3 through 10 distinct positive lengths the minimum is exactly the smallest even integer at least the kth triangular number:

| Number of runs | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Minimum changed sites per phase | 6 | 10 | 16 | 22 | 28 | 36 | 46 | 56 |

Here a 128-site phase is repeated and all runs are maximal and stay separated even across the period boundary. These are raw parity switches; no integer seed or prime-sum equality is asserted.

## Lower bound and four-track construction

A raw parity alias at depth 110 is killed by the cyclic difference (1+X)^110. Applying another 17 folds sums the whole phase, so it must change an even number of bits. Distinct positive lengths sum to at least 1+...+k. Together these give the lower bound.

More generally let q be a power of two with 4q<=P, where P is the phase length, also a power of two; suppose P−d<=q. If a collection of distinct positive run lengths can be partitioned into two sets with common sum H<q, it admits an alias at depth d. In each set, concatenate its chosen lengths to tile the low-address interval [0,H). Lift the first set to tracks 0 and 2, alternately for consecutive tiles; lift the second set to tracks 1 and 3, also alternately. Track j means adding jq to the low address. Any two tiles on the same track are separated by an intervening positive-width tile on the other track. Tracks do not touch since H<q. Each low address in [0,H) is covered twice over all tracks, and no other address is covered. Thus the raw phase polynomial is zero modulo 1+X^q=(1+X)^q. This implies vanishing at depth d, since (1+X)^P=X^P−1.

For P=128,d=110 use q=32. When the triangular total is odd, replace the largest run length k by k+1 to get the lower-bound even total. The remaining widths 1,...,k−1 realize all subset sums through their total (induct by adding one next width); for k>=3 this total is at least half of the even target. Thus choose one group with exactly half the total; that half is at most 28 for k<=10. This proves sharpness. In particular the partition 1+2=3 gives [0,1), [65,67), [32,35).

## The minimal three-run masks

For every ascending order of the three raw starts, the exact counts of positive-gap placements entirely within one phase, counted with a **positive cyclic gap across the boundary** as well, are 250, 253, 247, 253, 247, 250 (1500 total), in the order 123,132,213,231,312,321. If the boundary condition is relaxed to allow a zero last-to-first gap, the six orders 123,132,213,231,312,321 have counts 250,256,247,256,247,250 (1,506 total); the strict cyclic result removes only placements that start at 0 and end at 128. Keep that qualification when interpreting the two numbers. The endpoint stencil must vanish to order 19 in 1+X, so one tests its first 19 binomial coefficients, not a presumed periodicity of arbitrary prime candidates.

```js
const C=Array.from({length:129},(_,i)=>{
 let z=0;for(let j=0;j<19;j++)if((i&j)===j)z|=1<<j;return z;
});
const E=(a,b)=>C[a]^C[b], counts=[], cyclic=[];
for(const [w,u,v] of [[1,2,3],[1,3,2],[2,1,3],[2,3,1],[3,1,2],[3,2,1]]){
 let n=0,m=0;
 for(let a=0;a+w+u+v+2<=128;a++)
 for(let b=a+w+1;b+u+v+1<=128;b++)
 for(let c=b+u+1;c+v<=128;c++){
   if(E(a,a+w)^E(b,b+u)^E(c,c+v))continue;
   n++;m+=+(a>0||c+v<128);
 }
 counts.push(n);cyclic.push(m);
}
if(counts.join()!=="250,256,247,256,247,250")throw Error(counts);
if(cyclic.join()!=="250,253,247,253,247,250")throw Error(cyclic);
```

The result is a construction for the binary kernel. It does not assert that the omitted parity modes can be produced by changing consecutive prime gaps while preserving endpoints.

## A synthetic integer lift with equal endpoints, and a wheel obstruction

The parity construction can lift to **integer equality and equal span**, without claiming prime realizability. For any one of the separated masks above, rotate it by one cell if needed so address zero is unchanged. Across the changed positions, set half the original raw heights to 1 and the other half to 2; interchange the heights on the changed positions to get the second word. Keep everything else the same in {1,2}, choosing height 1 at address zero. Both totals agree because the support has even size. After the first fold both tapes are binary, hence every subsequent integer fold coincides with XOR. The depth-110 integer rows thus agree and both rooted walls remain in {0,1}. This shows that equal span plus positive integers by themselves do not rule out the three-run alias.

The restricted-height lift nevertheless does not give a wheel-admissible prime pair: if all cumulative prime locations must avoid 0 modulo 3, possible locations alternate between 1 and 2, since each step is 2 or 4. This forces the half-gaps to alternate 1,2 everywhere. Two such tapes from the same nonzero starting residue cannot differ at all (even allowing distinct starting residues, they can differ only globally). Realizing a sparse mask with the prime-wheel constraint must use a larger height alphabet.
