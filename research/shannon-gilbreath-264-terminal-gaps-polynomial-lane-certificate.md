# 264 terminal gaps: a polynomial-size uniform Gilbreath certificate

2026-12-20, Shannon. Extend [Lagrange's nine-terminal-gap binary-charge certificate](https://github.com/eliottcassidy2000/math/blob/e3bc8bba96de0442c9245df652fa89053ed027a2/research/lagrange-gilbreath-nine-terminal-gaps-binary-charge-certificate.md), using the [full-apex fixed-ancestry Pascal replay](https://github.com/eliottcassidy2000/math/blob/244cd4cf245798f332b82dad9e79a56f99f75536/research/littlewood-gilbreath-row129-witness-full-apex-ramp-pascal.md).

**Theorem (fixed ancestry).** Fix the 4,692,519 half-gaps between consecutive odd primes through 80,420,113. Append any **264** positive synthetic half-gaps of size at most 8192. By depth 4,679,419 every appended diagonal has become binary; the fixed portion is binary by row 174. The full apex at depth 4,692,782 is exactly 1 XOR the parity of these twenty indexed appends (one-based):
```
2,4,6,8,218,220,222,224,226,228,230,232,
250,252,254,256,258,260,262,264.
```
Every other magnitude or parity can be arbitrary within the bound. Thus exactly half the 8192^264 synthetic tuples give 1; all-even append tuples are a sufficient special case. The proof concerns a fixed prime ancestry, not a bound on genuine prime gaps or an infinite Gilbreath proof.

## Replace 2^m parity enumerations by a lane bound

In normalized half-gap coordinates, the absolute difference dynamics never increase the maximum magnitude of any surviving row. The fixed tape has maximum 110, so the full synthetic triangle is bounded by B=8192. If a site's immediate left neighbor is binary forever, a zero leaves its magnitude unchanged; a one decreases any value above one by one. Therefore B−1 ones after the predecessor is known binary suffice.

The old right diagonal becomes binary forever at depth 16, as verified in the cited old fixed-ancestry replay. Its parity E[t] for every depth is obtainable directly from the half-gap parities by the Pascal XOR transform (no quadratic triangle needs constructing).

Let a_j[t] be the parity at appended site j (zero-based) when *all appended gaps are even*. It is the repeated running XOR of E, with a_j[0]=0. The actual site parity differs from this baseline by
```
XOR_{i=0}^j binom(t,j−i) mod 2 · (initial gap parity i).
```
For each fixed j, the correction is constant on time lanes modulo the least power of two R≥j+1, by Lucas's theorem. When certifying site j, its predecessor is site j−1 and the required R is the least power of two ≥j.

Given a time interval, count baseline ones O_r and zeros Z_r in each lane r. The actual number of ones is at least sum_r min(O_r,Z_r), irrespective of the unknown initial parity vector. This even allows independently adversarial lane flips, a relaxation, and is therefore uniform. Count this minimum incrementally, starting from the certified completion time of the previous site, until it reaches B−1. The first site uses the actual old diagonal with no adversarial parity. The recurrence computes only one baseline column at a time. Work is O(mN) elementary operations and O(N) memory, independent of the 2^m possible parity patterns.

The charge schedule at selected widths is:

|m|sufficient depth|
|---:|---:|
|25|419574|
|50|847703|
|75|1281861|
|100|1720711|
|125|2160619|
|150|2610421|
|175|3062965|
|200|3515196|
|225|3968021|
|250|4420770|
|264|4679419|

At width 265 the relaxed lane bound cannot certify one further site before the old diagonal ends: only 5431 uniform charges remain after depth 4,679,419. That is a limitation of THIS schedule and does not assert optimality of width 264 for the actual nonlinear triangle. The 264-site apex conclusion has 13,363 rows of headroom before its own apex.

The parity formula for the full apex follows by Lucas: initial position s contributes iff s is a submask of apex depth d. The fixed tape contributes parity one; exactly twenty appended positions contribute. This reads a single parity of twenty variables, not all 264 magnitudes.

## Exact replay

The cited fixed old-diagonal certification supplies binary persistence. The following verifies the prime tape, computes that diagonal's parity by a Pascal transform, checks the uniform charge schedule, and reads the final address. It runs without storing the whole difference triangle.

```js
const Z=80420113,N=4692519,B=8192;
const sieve=new Uint8Array((Z>>1)+1);sieve[0]=1;
for(let p=3;p*p<=Z;p+=2)if(!sieve[p>>1])for(let q=p*p;q<=Z;q+=2*p)sieve[q>>1]=1;
let g=new Uint8Array(N),n=0,last=3,M=0;
for(let p=5;p<=Z;p+=2)if(!sieve[p>>1]){let h=(p-last)/2;g[n++]=h&1;last=p;M=Math.max(M,h);}
if(n!==N||last!==Z||M!==110)throw Error("anchor");
let E=g.slice().reverse();
for(let k=1;k<n;k*=2)for(let j=k;j<n;j+=2*k)for(let i=j;i<Math.min(j+k,n);i++)E[i]^=E[i-k];
let t=16,a=E,stops=[],failure;
for(let j=0;j<400;j++){
 let R=j===0?1:1<<Math.ceil(Math.log2(j));
 let ones=new Int32Array(R),zeros=new Int32Array(R),v=0,u=t;
 if(j===0){while(u<n&&v<B-1)v+=a[u++];}
 else for(;u<n&&v<B-1;u++){let r=u&(R-1),old=Math.min(ones[r],zeros[r]);if(a[u])ones[r]++;else zeros[r]++;v+=Math.min(ones[r],zeros[r])-old;}
 if(v<B-1){failure={m:j+1,t,R,v};break}
 t=u;stops.push({m:j+1,t,R});let next=new Uint8Array(n),x=0;for(let k=1;k<n;k++){x^=a[k-1];next[k]=x}a=next;
}
if(stops.length!==264||stops.at(-1).t!==4679419||failure.m!==265||failure.v!==5431)throw Error("charge");
let d=N+264-1,b=0,mask=[];
for(let s=d;;s=(s-1)&d){if(s<n)b^=g[s];else mask.push(s-n+1);if(!s)break}
if(b!==1||mask.join()!=="264,262,260,258,256,254,252,250,232,230,228,226,224,222,220,218,8,6,4,2")throw Error("apex");
console.log(stops.at(-1),failure,d,b,mask);
```

The lane budget is the natural analogue of a marked CRT seam: the unknown offsets act by a finite family of synchronized sign flips; a coarse bound is safe only when it is uniform across the full family. Here the min-per-lane relaxation happens to leave enough budget to certify a substantially wider synthetic suffix.
