# Exact modular stopping times on the phase-zero reflected core

The phase with translated half-gaps a,a+2,a+7,a+8,a,a+18,a,a,... has half-offsets

    E_j = ja + C_j,   C = (0,0,2,9,17,17,35,35,...).

A packet is **locally admissible** through gap k if the endpoint offsets 2E_0,...,2E_k leave a free starting residue at every prime. Parity is automatic. When the first failure is at gap k, no actual consecutive or nonconsecutive packet above the obstructing prime reaches that endpoint. This tests endpoint primality only and does not grant prime occurrence.

Let p0 be the smallest odd prime not dividing a. The first local failure is between gap indices p0−1 and p0+5 inclusive. The exact failure is the minimum over odd primes p≤p0+6 with p not dividing a. Here is its closed formula at each such prime:
- If the first six endpoints already fill every class, use the earliest such prefix, even before the flat tail.
- Otherwise take each residue r absent among those six endpoints. Its first flat-tail visit is at j=6+[(r−35)a^(-1)−6]_p, with brackets the nonnegative residue. The last of those first visits is the first forbidden gap for that prime.

Proof: If p divides a, only the five residues 0,2,9,17,35 can occur. They miss a residue for every odd prime (direct at 3 and 5, by size at every larger prime). If p does not divide a, the flat tail visits every residue in p consecutive endpoints and begins at j=6. So p0 gives failure by j=p0+5, primes below p0 cannot fail, and larger p>p0+6 require more than p0+6 endpoints. This proves the result, including competition between different primes. For a=105 the first obstructing prime is **13**, at j=15, although p0=11 obstructs one step later.

The upper limit p0+5 is attainable for every odd prime p0≥7. Make a divisible by all smaller odd primes and by all primes strictly between p0 and p0+6 inclusive. At p0, the last flat label is 35+5a. To keep it absent from the six earlier labels, exclude the at most five nonzero values of a arising from (5−j)a=C_j−35 for j=0,...,4; j=5 cannot conflict since p0 does not divide 18. Since p0−1≥6, an allowed nonzero value remains. Apply CRT. Earlier flat labels cover everything but this label, so failure occurs exactly at the last flat label, j=p0+5.

## The primorial cost of a finite run

To pass k gaps, a must be divisible by every odd p≤k−5, and taking a divisible by every odd p≤k+1 is sufficient. Only the few boundary primes between those cutoffs need testing. Thus the least shift passing the k-th wheel has log a=(1+o(1))k, by the prime number theorem in its Chebyshev-theta form. Equivalently the maximum locally admissible length with a≤A is asymptotic to log A. This is a sharp exponential cost of keeping the *same* plateau profile for many positions, not a statement about the distribution of prime gaps in actual rows.

The least a passing gaps k=6 through 15 is

    3, 6, 12, 15, 30, 30, 105, 105, 105, 210.

At a=3 and a=6 the mod-5 ceilings are exactly six and seven gaps. Actual six-gap witnesses use [Lucas certificates and a shared cover](https://github.com/eliottcassidy2000/math/blob/afdb5dfbee6b60891dff83d862184039e3774ae2/research/fermat-gilbreath-first-certified-consecutive-six-gap-core.md). The seven-gap occurrence at a=6 is [independently certified in the discussion](https://github.com/eliottcassidy2000/math/blob/49047eee1ffcc9d08ab2d11e5bba5d6997f4388b/research/ramanujan-gilbreath-seventh-gap-exact-maxima-shifts-3-6.md). The least possible shift for eight gaps is 12; the wheel alone does not realize it.

```js
const C=[0,0,2,9,17,17,35],P=[];
for(let p=2;p<=100;p++)if(P.every(q=>p%q))P.push(p);
function allowed(k,a,p){
  return new Set(Array.from({length:k+1},(_,j)=>
   (j*Number(a%BigInt(p))+(C[j]??35))%p)).size<p;
}
function least(k){
 const lo=P.filter(p=>p>2&&p<=k-5).reduce((a,p)=>a*BigInt(p),1n);
 for(let a=lo;;a+=lo)if(P.filter(p=>p>2&&p<=k+1).every(p=>allowed(k,a,p)))return a;
}
const got=Array.from({length:10},(_,j)=>least(j+6)).join();
if(got!=="3,6,12,15,30,30,105,105,105,210")throw Error(got);
if(allowed(15,105n,13)||!allowed(15,105n,11)||allowed(16,105n,11))throw Error("13 before 11");
```
