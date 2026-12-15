# A farthest-frontier decoder for few deletions on the actual prime tape

The [exact power-of-two deletion test](https://github.com/eliottcassidy2000/math/blob/c6302ccba8fb506be18a73e5805a9e786464a365/research/gilbreath_power_two_parity_run_prime_deletion_barrier_20261215.md) reduces a deletion-only parity repair to matching two subsequences. The [constant-lag screen](https://github.com/eliottcassidy2000/math/blob/8f8df014aab5cce78a5369ef9ae5409dfbe0613a/research/gilbreath-physical-deletions-force-constant-lag-seams.md) finds necessary long stretches. Here those stretches become exact jumps in an ordered search, rather than being counted independently. The frontier principle is the farthest-reaching edit-path idea in [Myers, §3](https://gi.cebitec.uni-bielefeld.de/_media/teaching/2013summer/818myers-1986-difference-algorithm.pdf#page=5). The new specialization uses a fixed-width band of prime-rank lags shared across starts.

For a power of two q, deleting k source labels from a 2q+k consecutive-prime block gives constant parity c across q cells at half-gap depth q−1 iff its two retained q-sign halves match with the second complemented by c. This is Lucas's identity (1+T)^q=1+T^q over F₂; the retained tape itself need not be consecutive. Fix a cut q+j, so the two source strings have lengths q+j and q+k−j. At deletion counts (a,b) on the respective sides, after t matched pairs the next two addresses are i+a+t and i+q+j+b+t, for the start index i. Their lag is q+j+b−a, always in [q,q+k].

For each of those k+1 lags, precompute the length of the consecutive matching stretch at every source index by one backwards scan, using the same parity c. For each fixed cut, keep only the largest matched-pair count t at each (a,b), clipped at target q. Take the larger of the two predecessor frontiers (delete on left or right), then jump over the entire matching stretch at the new lag. The frontier is exact: with offsets fixed, the endpoint of a greedy match stretch is a nondecreasing function of its starting pair count (later starts either lie in the same stretch or already exceed its end). And before q pairs, a deletion is legal whenever it remains within the allotted a≤j and b≤k−j. Induction on a+b proves no smaller predecessor can do better. Leftover deletions at the two tails can always be charged once q matches have been found. This also covers optional deletions at the beginning of the source interval. Backtracking cut and predecessor suffices to recover retained addresses.

The scan costs O(L(k+1)) once for a sign tape of length L and fixed q,c, and each start costs O((k+1)^3) over all cuts, independent of q after preprocessing. A bound on the physical merged gap does not follow from this frontier: a late deletion can cross a gap the earlier one did not. The cap remains a separate condition requiring the matched addresses (and the first right address for the inter-half seam). Do not reuse the cap-free dominance under such a cost.

## Finite replay with the first 20,000 consecutive odd-prime starts

| q | Min deletions c=0 | Min deletions c=1 |
|---:|---:|---:|
| 32 | 6 (10 starts) | 5 (1 start) |
| 64 | 14 (2 starts) | 16 (6 starts) |
| 128 | >28 | >28 |
| 256 | >28 | >28 |
| 512 | >28 | >28 |

The q=64 minima agree with the [independent exhaustive counts](https://github.com/eliottcassidy2000/math/blob/55de55ec85ba32ad2d26e21fb512d770255d7f08/research/nemenyi_gilbreath_64_cell_prime_deletion_and_pinned_counts_20261215.md). The larger exclusions are finite results, not an asymptotic bound. Verified the jump recurrence on 8,000 arbitrary binary cases against ordinary LCS over every cut.

```js
function build(x,q,K,c){const R=[];for(let e=0;e<=K;e++){const L=q+e,V=new Int32Array(x.length+1);for(let i=x.length-L-1;i>=0;i--)if((x[i]^x[i+L])===c)V[i]=V[i+1]+1;R.push(V);}return R;}
function works(i,q,k,R){const T=new Int32Array((k+1)*(k+1));for(let j=0;j<=k;j++){const B=k-j,w=B+1;for(let a=0;a<=j;a++)for(let b=0;b<=B;b++){const id=a*w+b,t=(a||b)?Math.max(a?T[id-w]:-1,b?T[id-1]:-1):0;const f=t+R[j+b-a][i+a+t];if(f>=q)return true;T[id]=f;}}return false;}
function reference(x,i,q,k,c){for(let j=0;j<=k;j++){const q1=q+j,q2=q+k-j;let D=new Int32Array(q2+1);for(let a=1;a<=q1;a++){let diag=0;for(let b=1;b<=q2;b++){const up=D[b];D[b]=(x[i+a-1]^x[i+q1+b-1])===c?diag+1:Math.max(D[b-1],up);diag=up;}}if(D[q2]>=q)return true;}return false;}
let seed=76543, checks=0;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>9)%n;};for(let t=0;t<8000;t++){const q=1+rnd(14),K=rnd(10),i=rnd(4),c=rnd(2),x=Array.from({length:i+2*q+K},()=>rnd(2));const R=build(x,q,K,c);if(works(i,q,K,R)!==reference(x,i,q,K,c))throw Error('LCS mismatch');checks++;}
const primes=[],N=310000,S=new Uint8Array(N+1);for(let p=2;p<=N;p++)if(!S[p]){if(p>2)primes.push(p);for(let j=p*p;j<=N;j+=p)S[j]=1;}const x=primes.map(p=>(p>>1)&1),out=[];
for(const [q,K] of [[32,12],[64,22],[128,28],[256,28],[512,28]])for(let c=0;c<2;c++){const R=build(x,q,K,c);function hits(k,stop){let found=[];for(let i=0;i<20000;i++)if(works(i,q,k,R)){found.push(i);if(stop)break;}return found;}if(!hits(K,true).length){out.push({q,c,k:'>'+K});continue;}let l=-1,h=K;while(h-l>1){const m=(l+h)>>1;if(hits(m,true).length)h=m;else l=m;}const ans=hits(h,false);out.push({q,c,k:h,n:ans.length,start:primes[ans[0]]});}
console.log({checks,out});
```
