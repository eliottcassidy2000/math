# Physical Gilbreath deletions force a constant-lag seam

This is a necessary local certificate for the
[actual-prime deletion model](https://github.com/eliottcassidy2000/math/blob/c6302ccba8fb506be18a73e5805a9e786464a365/research/gilbreath_power_two_parity_run_prime_deletion_barrier_20261215.md),
not a proof of convergence on the unedited prime tape.

Let (q) be a power of two, and number the source indices of a (2q+k)
prime window from zero. Suppose deleting (k) indices gives two (q)-bit
prime-sign halves which agree after a fixed complement (c). Write the
kept indices as (j_r=r+e_r), where (0le e_0lecdotsle e_{2q-1}le k).
Pair indices (j_r,j_{q+r}) for (0le r<q). Their lag is
(q+e_{q+r}-e_r), in **[q,q+k]**, not [q−k,q+k].
Break the paired sequence whenever either kept index fails to advance
by one. Each break spends at least one actual deletion, and distinct
breaks charge disjoint deleted indices. Hence there are at most (k+1)
stretches. On each stretch the left indices are consecutive and the
lag is constant, and each pair's sign XOR is (c). In particular a
surviving word must contain at least one such stretch of length
(lceil q/(k+1)ceil). No assumption on gaps or prime count enters.

This replaces one search over nonlinear edited tapes by at most (k+1)
unmodified shifted sign scans, without relaxing actual prime rank.
A uniform exclusion of these fixed-lag seams gives a deletion lower
bound without requiring a claim of independent edits. The converse is
false: one seam need not extend to (q) matched pairs. Further requiring
compatible ordered seams recovers the paired-address dynamic program.
This is the same distinction as a local phase match versus one globally
consistent set of marked attachments.

## Actual primes, finite screen only

First 20,000 starts among consecutive odd primes. The last two columns
give windows passing the necessary screen for c=0 and c=1, respectively,
not the number of successful deletions.

| q | k | c=0 | c=1 |
|---:|---:|---:|---:|
| 32 | 0 | 0 | 0 |
| 32 | 1 | 0 | 0 |
| 32 | 2 | 504 | 416 |
| 32 | 3 | 4910 | 4837 |
| 64 | 0 | 0 | 0 |
| 64 | 1 | 0 | 0 |
| 64 | 2 | 0 | 0 |
| 64 | 3 | 103 | 0 |
| 128 | 2 | 0 | 0 |
| 128 | 3 | 0 | 0 |
| 256 | 3 | 0 | 0 |
| 512 | 4 | 0 | 0 |

## Reproduce

```js
const Z=new Uint8Array(270000),p=[];
for(let i=2;i<Z.length;i++)if(!Z[i]){
  if(i>2)p.push(i);
  for(let j=i*i;j<Z.length;j+=i)Z[j]=1;
}
const b=p.map(i=>(i>>1)&1);
function screen(a,q,k,c){
 const quota=Math.ceil(q/(k+1));
 for(let d=0;d<=k;d++){
  let len=0;
  for(let i=0;i<q+k-d;i++){
   len=((b[a+i]^b[a+i+q+d])===c)?len+1:0;
   if(len>=quota)return true;
  }
 }
 return false;
}
for(let [q,k] of [[32,0],[32,1],[32,2],[32,3],[64,0],[64,1],
 [64,2],[64,3],[128,2],[128,3],[256,3],[512,4]]){
 let counts=[0,0];
 for(let a=0;a<20000;a++)for(let c=0;c<2;c++)if(screen(a,q,k,c))counts[c]++;
 console.log(q,k,...counts);
}
```

On the proof side, the target is now explicit: a pointwise bound on the
longest constant stretch of the actual two-point sign code in the narrow
lag band. Neither matching global prime-sign frequencies nor the absence
of one periodic block over a macroscopic logarithmic rank band guarantees
this short-window statement.
