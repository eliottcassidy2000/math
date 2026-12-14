# Height five: a right-endpoint test for long white runs

Let A_t(i) be the normalized prime half-gap triangle starting at 3. The top values are g_i; let b_t=A_t(0) mod 2. A hot wall value is at least two. This is a tier-five test, not an infinite proof of the Gilbreath conjecture.

Inputs audited: [Gauss's exact height-five charge profile](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md), [Shannon's row-two obstruction](https://github.com/eliottcassidy2000/math/blob/a478293dbbd1c48ce5a2eded15a15adc7e6cdd8e/research/gilbreath_small_origins_mod_three_and_last_charge_blackout_20261214.md), and [the exact constant-run strip identity](https://github.com/eliottcassidy2000/math/blob/83b78b288ba5f492ceb19b14f71be3c4f42dc48f/research/gilbreath_rule90_constant_wall_runs_exact_strips_20261214.md). Also see [centered endpoint tolls](https://github.com/eliottcassidy2000/math/blob/fe9405ed76a7122f989ab23f289f8ae854537a70/research/hardy_gilbreath_centered_endpoint_tolls_and_height_four_20261214.md) for the endpoint-residue principle.

## Strip endpoint, not a search over paths

[Gauss independently reported the rightmost strip](https://github.com/eliottcassidy2000/math/blob/e66742deb5df4c5bc4284faa04eada42e350e3d8/research/gilbreath_first_even_failure_forces_rightmost_mod_three_strip_20261214.md) during this pass. The additional preceding-endpoint condition below identifies the start of a run, and the replay screens a million depths.

Suppose n is the first hot wall depth and comes from an origin of height five. By Gauss's tier reduction, its height must be two, its first two unit tolls are at steps 0,1, and the only further unit toll is at the last odd wall depth r<n. In particular r≥2. Let s=n−r and Y=A_2. Necessary conditions are:

- Y is divisible by 3 on the exact interval [s,n−2] of length r−1;
- Y_(s−1) is not divisible by 3.

Thus the candidate n is the first time a run of row-two multiples of three grows to length r−1 at the right edge. If such a run in row two begins at j≥1, there is at most one candidate in that row-two run for a *fixed* last odd depth r, namely n=j+r. The test still works on arbitrarily long white runs; it does not assume a fixed trailing width.

Proof: because this is the first hot wall cell, the strip at depth r has value one at positions 0 through s−1 and value three at s. Indeed the intervening wall values are zero; the first mismatch of an odd strip arrives at the wall at its own offset, with height the absolute difference from the anchor 1. In the rows after r the positive height-two path therefore marches straight left from the right edge; its parents at step r are the 3 at s and the 1 at s−1. All prior tolls from row two to that 3 are zero. This implies that its whole row-two input [s,n−2] is divisible by 3: reconstruct modulo 3 from the apex and the skipped sibling (zero) on each step, using signed adjacent differences, or apply the row-gcd identity on this cone. The 1 at s−1 uses the interval [s−1,n−3], which differs only by replacing the endpoint. If Y_(s−1) were divisible by 3 so would this 1. This proves the test.

Without assuming a first failure, a height-five hot wall arrival still requires *some* row-two interval of length r−1 entirely divisible by 3 inside the cone. This weaker test is enough for the finite run below.

## Fast finite screen

On the first 1,000,000 half-gaps starting at 3 (through prime 15,485,917), the longest row-two block divisible by 3 has length 19, whereas every even wall endpoint of depth at least 256 has last odd depth r>20. Thus no height-five seed can feed a hot wall cell anywhere in this range, even without assuming the earlier wall is good. The first 256 wall cells were checked directly. There are 500,177 even endpoints, longest trailing white run 21, and zero matches of the right-endpoint predicate with r≥3. These are sieve and finite linear-transform checks, not a new range for full Gilbreath verification. They do not exclude higher origins.

The fast subset Pascal transform makes the parity wall in O(N log N) via the butterfly B[mask+s] xor= B[mask] for every address with bit s absent. Lucas gives the target coefficient. Row two is local, and its suffix runs are computed in one scan, not by expanding a million-row triangle. A prime-input proof that the row-two divisible runs are too short at the required endpoints remains open.

```js
const L=16000000,N=1000000;
const z=new Uint8Array(L+1),P=[3];
for(let p=3;p*p<=L;p+=2)if(!z[p])for(let q=p*p;q<=L;q+=2*p)z[q]=1;
for(let p=5;p<=L&&P.length<=N;p+=2)if(!z[p])P.push(p);
if(P.length!==N+1)throw Error(P.length);
const X=P.slice(1).map((p,i)=>(p-P[i])/2), B=new Uint8Array(2**Math.ceil(Math.log2(N)));
X.forEach((x,i)=>B[i]=x&1);
for(let s=1;s<B.length;s*=2)for(let a=0;a<B.length;a+=s*2)for(let j=a;j<a+s;j++)B[j+s]^=B[j];
const direct=X.slice(0,256);for(let t=0;t<256;t++){if(direct[0]>1||(direct[0]&1)!==B[t])throw Error(t);for(let i=0;i<255-t;i++)direct[i]=Math.abs(direct[i+1]-direct[i]);}
const Y=X.slice(2).map((x,i)=>Math.abs(Math.abs(x-X[i+1])-Math.abs(X[i+1]-X[i])));
let smallAtLarge=0,r=0,run=0,even=0,candidates=[],long=0,maxRun=0,maxRow=0,claimBound=0,globalMax=0;
for(let n=1;n<N;n++){
 if(n>=2){run=(Y[n-2]%3===0)?run+1:0;globalMax=Math.max(globalMax,run);}
 if(B[n]){r=n;continue;}
 even++;if(n-r>maxRun){maxRun=n-r;maxRow=r}
 if(r>=66&&n-r>64)long++;
 if(n>=256&&r<=20)smallAtLarge++;
 if(r<3)continue;
 if(run===r-1)candidates.push([n,r,run]);
 if(r>=66&&n-r<=64)claimBound++;
}
if(globalMax!==19 || smallAtLarge!==0 || candidates.length!==0)throw Error('tier five screen');
console.log({smallAtLarge,N,lastPrime:P.at(-1),even,maxRun,maxRow,globalMax,candidates:candidates.slice(0,150),total:candidates.length,long,claimBound});
```
