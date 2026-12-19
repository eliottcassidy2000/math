# A common late Rule 90 shell can carry sharply priced raw erasure checks

The [two-observer gluing](https://github.com/eliottcassidy2000/math/commit/8765758448c85cbf52c79d4fe3323c4e25f7fb90) is optimal without faults. Allow arbitrary fixed positions and times for the raw samples, still all inside one dyadic shell [B,2B) chosen as late as desired. Here one missing raw bit costs exactly two extra samples when the finite disturbance support contains both parities. Correcting one wrong raw bit costs at most one sample more than the Hamming lower bound per nonempty parity rail. These are errors in publicly observed finite CA samples, not errors in the initial data or a cryptographic task.

Let the allowed source be a finite interval, with n₀ even and n₁ odd input positions. Every raw Rule 90 bit sees **at most one** parity rail: all paths from a fixed time and site start at positions congruent modulo two. It follows that exact one-erasure recovery needs n_i+1 samples assigned to every nonempty rail. Likewise one-error correction needs at least n_i+r_i on each rail, where r_i is the least r with n_i+r+1≤2^r. For the latter bound the 2^n_i possible vectors in that rail require disjoint radius-one binary balls in its own report coordinates, with the other rail fixed. These lower bounds are for fixed banks.

## Construct the samples in the very same shell

Number one parity rail as L+2i, i=0,…,n−1. Use a large dyadic B, bigger than four times n. At time B, observe site L+2i+B to read the individual bit i: the two impulse positions at dyadic time are separated by 2B, so the other input is outside the finite support. To read parity of the entire rail use t=2B−1 and x=t+L. In general a sample at x=t+L−2c has coefficient binom(t,i+c) mod 2 at bit i. This follows by unrolling the two-neighbor convolution, with the coefficient zero outside 0≤i+c≤t.

This yields exactly n+1 samples per rail for one flagged erasure, using the individual reads and the one parity read. For one wrong bit let r'=ceil(log₂(n+1)). For every address bit j<r', use time 2B−1−2^j and c=1+2^j in the formula. All i+c lie below B, so Lucas makes this sample test only whether bit j in i+c is **zero**. Adding 2^j flips that bit, thus its check row is exactly the j-th bit of the positive index i+1. The n column labels consisting of a leading one and the r' binary address bits are distinct and have weight at least two. Taken together with the identity reads, this gives a systematic code of distance at least three: for one changed data coordinate there are at least two check changes; for two changed coordinates some check changes; for three or more the data bits suffice.

The total on each rail is n+1+ceil(log₂(n+1)), at most one above the sphere bound. It attains that bound whenever n+ceil(log₂(n+1))+1 exceeds 2^ceil(log₂(n+1)), including n a power of two. The two rails can use the same B, and their raw observations do not coincide. This explicitly distinguishes raw read faults from the whole-observer packet faults in the reflection model.

```js
function construct(n){
 const r=Math.ceil(Math.log2(n+1)),B=2**(r+2),make=(t,c)=>Array.from({length:n},(_,i)=>+(((i+c)&t)===(i+c)));
 const M=[...Array.from({length:n},(_,i)=>make(B,-i)),make(2*B-1,0),...Array.from({length:r},(_,j)=>make(2*B-1-2**j,1+2**j))];
 // Negative indices in an actual kernel are zero: mask test already rejects them.
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(M[i][j]!==+(i===j))throw Error("identity");
 let seen=new Set();for(let i=0;i<n;i++){
   let v=M.slice(n).map(r=>r[i]).join("");
   if(v.replaceAll("0","").length<2||seen.has(v))throw Error("parity code");
   seen.add(v);
 }
}
for(let n=1;n<=128;n++)construct(n);
```
