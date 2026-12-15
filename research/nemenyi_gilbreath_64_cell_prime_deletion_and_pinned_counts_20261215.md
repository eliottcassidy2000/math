# Exact 64-cell prime-deletion threshold and anchored counts

Extend the [power-of-two deletion model](https://github.com/eliottcassidy2000/math/blob/c6302ccba8fb506be18a73e5805a9e786464a365/research/gilbreath_power_two_parity_run_prime_deletion_barrier_20261215.md) to q=64 (depth 63 from the half-gap row). The input always consists of observed consecutive odd primes; a repair removes entries and never relocates or substitutes one. Among the first 20,000 source starts, indexed from 3:

| Target parity | Minimum deletions | Qualifying source starts at that budget | Smallest maximum retained prime gap | Number of pairs (source start, retained tape) at that gap |
| --- | ---: | ---: | ---: | ---: |
| 0 | 14 | 2 | 66 | 12,960 |
| 1 | 16 | 6 | 46 | 344,400 |

Parity zero attains the gap 66 from starts 42,751 and 42,767, with 6,480 retained tapes each. Parity one attains 46 from 195,973, 195,977, 195,991, and 195,997, with 86,100 each; its other two starts have optimal caps 60 and 48. At **each** of the eight qualifying starts, every optimal-cap tape keeps both original endpoints. In particular forcing both endpoints does not worsen the minimum deletion/gap pair at either parity. Counts are for tapes in a specified source window. The deleted labels are not reinserted and the remaining list is generally no longer consecutive.

The lower bound on deletions follows from longest common subsequence between the two sign halves, complementing the right half for parity one. For free endpoints it suffices to reject budget k−1, since any solution at a smaller budget extends to a larger window by deleting the newly appended primes. At the minimum budget, compute the cap with the across-split gap included and count optimal tapes by a distinct-path recursion. Unlike testing feasibility, counting requires a unique split: we define s to be *the first retained index on the right*. Otherwise a tape with deletions at the seam would be counted more than once. For fixed s every tape gives exactly one increasing sequence of matched pairs. Each transition is allowed only when both actual prime gaps are at most the desired cap, and the final left index must also fit the gap to s. Sum integer path counts. Running again with the two physical endpoints forced gives the same counts here; this is a finite property, not something the general recursion assumes. The recurrence is an ordered, weighted analogue of the [marked matrix chart](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-binary-matrix-halves): the shortcut depends on retaining the index that makes the boundary condition a genuine seam.

## Replay

Prepend the JavaScript sieve and the functions `lcs`, `hits`, `cap` in the [pinned deletion replay](https://github.com/eliottcassidy2000/math/blob/c6302ccba8fb506be18a73e5805a9e786464a365/research/gilbreath_power_two_parity_run_prime_deletion_barrier_20261215.md#replay-javascript), ending before its outer verification loop.

```js

function count(a,q,k,c,B,pin){
 const T=p.slice(a,a+2*q+k),N=T.length;
 const eq=(i,j)=>(((T[i]^T[j])>>1)&1)===c;
 let ans=0n;
 for(let s=q;s<=q+k;s++){
  let D=new Map;
  for(let i=0;i<=s-q;i++)if((!pin||i===0)&&eq(i,s))D.set(i*N+s,1n);
  for(let h=1;h<q;h++){
   const E=new Map;
   for(const [code,w] of D){
    const i=Math.floor(code/N),j=code%N;
    for(let u=i+1;u<=s-q+h&&T[u]-T[i]<=B;u++)
     for(let v=j+1;v<=N-q+h&&T[v]-T[j]<=B;v++)
      if(eq(u,v))E.set(u*N+v,(E.get(u*N+v)??0n)+w);
   }D=E;
  }
  for(const [code,w] of D){const i=Math.floor(code/N),j=code%N;if(T[s]-T[i]<=B&&(!pin||j===N-1))ans+=w;}
 }return ans;
}

const checks=[
 {c:0,k:14,ids:[4469,4470],caps:[66,66],counts:[6480,6480]},
 {c:1,k:16,ids:[12056,12629,17653,17654,17655,17656],
  caps:[60,48,46,46,46,46],counts:[0,0,86100,86100,86100,86100]}
];
for(const {c,k,ids,caps,counts} of checks){
 if(hits(64,k-1,c).length!==0||hits(64,k,c).join()!==ids.join())throw Error("deletion threshold");
 const opt=Math.min(...caps);
 for(let i=0;i<ids.length;i++){
  const a=ids[i], B=cap(a,64,k,c);
  if(B!==caps[i])throw Error("cap");
  if(count(a,64,k,c,opt,false)!==BigInt(counts[i]))throw Error("global count");
  const own=count(a,64,k,c,B,false);
  if(own===0n||count(a,64,k,c,B,true)!==own)throw Error("pinned count");
 }
 console.log(c,k,ids.map(i=>p[i]),opt,counts.reduce((a,b)=>a+b,0));
}
```

This extends the exact finite physical deletion barrier; it does not extrapolate a threshold on actual prime runs at arbitrary starts and does not establish Gilbreath's conjecture.
