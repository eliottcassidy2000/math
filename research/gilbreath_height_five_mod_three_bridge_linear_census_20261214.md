# A height-five bridge forces a run of 1 mod 3 in row one

Use the [three initial motifs and global height-four extinction](https://github.com/eliottcassidy2000/math/blob/8261252af52c194467e48d627f4602180245f549/research/gilbreath_height_four_prime_wheel_extinction_20261214.md), the [forced-gcd toll times](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md), and [Shannon's mixed-modulus blackout](https://github.com/eliottcassidy2000/math/blob/a478293dbbd1c48ce5a2eded15a15adc7e6cdd8e/research/gilbreath_small_origins_mod_three_and_last_charge_blackout_20261214.md). All input data are consecutive odd-prime half-gaps, beginning at 3.

## The stronger row-one criterion

For a height-5 source to feed an orange wall at depth d, it must pay 1,1 at the first two steps, then a final 1 at the last odd wall depth r<d. The middle bridge from row two to row r is at height 3 with zero tolls. The full row-two slice in the cone of this row-r parent is thus divisible by 3. Therefore the row-one slice directly above it is **constant mod 3**, since consecutive entries have differences divisible by 3. It contains the first two adjacent differences of the route's initial three-gap block. For the only three blocks (4,5,1), (6,5,1), and (5,1,2), or reverses, those differences are (1,4) or (4,1). Thus the constant is **1**, not merely an arbitrary congruence class.

The row-one slice of a depth-r cell has length r. Define L(d) as the longest run of residue 1 mod 3 among the first d entries of row one of the prime tape. Necessarily r<=L(d). Thus a candidate height-5 arrival would have to follow a trailing white run of length at least d-L(d). This throws away absolute heights below row one and uses only one ordinary difference row and Rule 90.

## Unconditional proportional blackout requirement

Let B(d) count starts of three consecutive primes all in the same class 1 mod 3 and wholly within the first d+2 odd primes. Each gives a distinct residue-zero blocker in row one. Consequently L(d)<=d-B(d). By [Maynard, Dense clusters of primes in subsets, Theorem 3.3](https://doi.org/10.1112/S0010437X16007296), use m=2 and q=3, a=1; restrict the starting prime to the third-from-last of the d+2 prime prefix, so both successors are still inside. This gives B(d)>=c d for some c>0 for all sufficiently large d. In particular a hypothetical orange from height 5 must have a white run of length at least c d, opposite to interior persistence at a fixed seed. This theorem does not bound all actual white-run lengths or assert the height-5 tier is closed at unbounded depth.

## Exact replay through depth 1,048,575

The first 1,048,576 half-gaps end at prime 16,290,089. The longest mod-3 row-one run of ones is 20. The longest wall-parity zero run in the same prefix is 21. No even depth has 2<=r<=L(d), including the initial depths. This certifies the entire height-5 tier in that finite prefix without computing the integer triangle. Higher origins are not tested. A standard subset-XOR transform of the half-gap bits computes the wall by Lucas's theorem.

```js
const N=1<<20, lim=17000000, b=new Uint8Array(lim);
for(let i=2;i*i<lim;i++) if(!b[i])
  for(let j=i*i;j<lim;j+=i)b[j]=1;
const p=[];
for(let i=3;i<lim&&p.length<=N;i+=2)if(!b[i])p.push(i);
if(p.length!==N+1||p.at(-1)!==16290089)throw Error("sieve");
const g=Int16Array.from(p.slice(1),(q,i)=>(q-p[i])/2);
const w=Uint8Array.from(g,x=>x&1);
for(let h=1;h<N;h*=2)
  for(let i=0;i<N;i++)if(i&h)w[i]^=w[i^h];
let r=-1, run=0, L=0, maxWhite=0, candidates=0;
for(let d=0;d<N;d++){
  if(d){
    run=Math.abs(g[d]-g[d-1])%3===1 ? run+1 : 0;
    L=Math.max(L,run);
  }
  if(w[d])r=d;
  else {
    maxWhite=Math.max(maxWhite,d-r);
    if(r>=2&&r<=L)candidates++;
  }
}
if(L!==20||maxWhite!==21||candidates!==0)throw Error([L,maxWhite,candidates]);
```
