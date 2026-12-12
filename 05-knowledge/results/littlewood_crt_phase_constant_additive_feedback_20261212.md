# Physical CRT phase recovery: r + k log₂ r + O_k(1)

On the [reflected-digit CRT family](hadamard_crt_independent_phase_bits_sharp_raw_probe_lower_20261212.md), physical triple counts realize precisely [subcube tests](hadamard_crt_independent_phase_noisy_subcube_banks_20261212.md): test whether any specified set of coordinates agrees with a specified pattern, without asking arbitrary parities. Let r≥1 be the number of phase bits, k the maximum number of arbitrary false replies, and s the number of flagged erasures.

**For fixed k, the worst-case adaptive cost is r + k log₂ r + O_k(1) + s.** An explicit upper bound is
```
r + k ceil(log₂ r) + 2k(k+2) + s.
```
This removes the log-log term from treating each mismatch as a separate fully lie-resilient ordered search. The [exact one-lie recurrence](https://github.com/eliottcassidy2000/math/commit/6a4567fdd35fb1880232338ee540d85847c58de9) remains sharper at k=1.

## An intentionally unprotected binary search

Read the r bits once by singleton tests and keep a tentative word x. Each true mismatch between x and the hidden word already certifies one distinct lie in this initial scan. A *charged attempt* will certify either one of those distinct initial lies or a distinct lie in a later search transcript.

After j charged attempts, at most k−j lies can still occur, so a test repeated 2(k−j)+1 times gives a reliable bit by majority. Use this to test whether the whole tentative word is correct; stop if so. Otherwise an ordinary, **unprotected** prefix binary search gives a proposed mismatch i in at most ceil(log₂ r) reads. Its comparisons are physical subcube tests of x on prefixes. Reliably test whether the singleton i matches x.

- If it disagrees, flip it. It was one of the original wrong positions, and its initial lie has not previously been charged. Never flip a bit unless the reliable singleton test certified it was wrong.
- If it agrees, do not flip it. With no lie during the just-completed binary search, the comparisons would have found the first mismatch. Thus charge at least one lie in that failed search. It cannot be a lie already charged on an earlier attempt.

This certifies one additional, disjoint lie per attempt. After k attempts there cannot be an outstanding mismatch, since it would certify an additional uncharged initial lie. No final validation is needed at that point. There are at most k ordinary searches, and at most two reliable tests at each j=0,…,k−1, for the stated bound. Erasures are simply retried and add at most s. If an arbitrary raw report is not one of the possible truthful counts, map it to an arbitrary bit; this does not increase the number of erroneous nonerased answers.

The contrast with [ordinary binary search against lies](https://people.csail.mit.edu/rivest/pubs/RMSKW80.pdf) is that the decoder may intentionally lose a whole search: an unsuccessful attempt consumes the same shared budget as a true mismatch. Correcting each ordered search in isolation misses that trade.

## Matching fixed-k asymptotics and scope

The binary transcript sphere bound gives 2^(q−r)≥Σ_(i=0)^k binom(q,i) at worst-case depth q without erasures. It applies here by restricting the raw adversary to binary flips, including for constant queries by assigning one false reply symbol. Pad short paths to depth q. For a fixed hidden word, a prescribed set of lie positions gives a distinct full path, since the first differing lie position gives a different answer to the same query. Strategies recovering different words need disjoint transcript sets. Therefore q≥r+k log₂ r−log₂(k!)+o_k(1) as r→∞. An adversary can force the first s probes to be erasures and then use the same bound on nonerased depth, proving the additive s lower term too. Equality with the sphere bound for k≥2 is not established.

The claim is for the constructed physical phase family, where all the tests used above are available. It does not turn an arbitrary marked row into a phase cube or justify arbitrary parity queries.

## Exact finite replay

Over r=1,…,6 and k=0,…,3, the following checks all 1,767,598 pairs of a hidden word and a set of at most k flip positions up to the proved query cap (including flips after early stopping). This replays the algorithm in the exact subcube dictionary, not an unrestricted yes/no oracle.

```js
function decode(r,k,read){
 let proposal=0;
 for(let i=0;i<r;i++)if(read(1<<i,1<<i))proposal|=1<<i;
 const all=(1<<r)-1;
 for(let j=0;j<k;j++){
   const repeat=(mask)=>{
     let yes=0;
     for(let l=0;l<2*(k-j)+1;l++)yes+=+read(mask,proposal&mask);
     return yes>k-j;
   };
   if(repeat(all))return proposal;
   let lo=0,hi=r-1;
   while(lo<hi){
     const mid=(lo+hi)>>1,mask=(1<<(mid+1))-1;
     if(read(mask,proposal&mask))lo=mid+1;
     else hi=mid;
   }
   if(!repeat(1<<lo))proposal^=1<<lo;
 }
 return proposal;
}

let checks=0;const worst={};
for(let r=1;r<=6;r++)for(let k=0;k<=3;k++){
 const cap=r+k*Math.ceil(Math.log2(r))+2*k*(k+2);
 let maximum=0;
 for(let x=0;x<(1<<r);x++){
   const flips=new Set();
   function enumerate(start,left){
     let n=0;
     const got=decode(r,k,(mask,pattern)=>{
       const bit=(x&mask)===pattern;
       return bit!==flips.has(++n);
     });
     if(got!==x||n>cap)throw Error(JSON.stringify({r,k,x,got,n,flips:[...flips]}));
     checks++;maximum=Math.max(maximum,n);
     if(left)for(let pos=start;pos<=cap;pos++){
       flips.add(pos);enumerate(pos+1,left-1);flips.delete(pos);
     }
   }
   enumerate(1,k);
 }
 worst[r+","+k]=maximum;
}
console.log({checks,worst});
```
