# Mixed-size guards cost only O(M/log M) at the shortest high-modulus hull

The [large-guard frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/90078eca8ce4fea51d364dbfc26a3054ccae2bd9/research/gilbreath-high-modulus-disjoint-hull-guard-frontier.md) requires every additional guard prime to exceed the hull, and its sharp cost is linear in M. **If guard sizes may be mixed, the same shortest hull 4M+1242 admits a full composite-guard certificate with O(M/log M) additional primes.** No change to its translated windows or its legal phase through 31 is needed. This is an upper bound, not a matching lower bound or a consecutive-prime realization.

The [shortest placement](https://github.com/eliottcassidy2000/math/blob/8689208f20ee9f145b8b144326f138a0c204e422/research/littlewood-gilbreath-fivegram-sharp-hull-high-modulus.md) is admissible. In particular every prime p>31 permits a residue avoiding the required sites, since there are at most 32 such sites and p≥37. Retain any legal phase mod 31#. At each prime 37≤p≤z choose one such residue independently and combine them by CRT with the old wheel. For sufficiently large positive starts in this class, each interior site hit by one of those residues is composite. The remaining sites in either window are a translated interval sifted by exactly one prescribed residue modulo every prime through z. Its population is bounded uniformly in the translation and in the chosen admissible residues, as follows.

## An elementary uniform weight calculation

For d squarefree, d≤z, let r_d be the CRT class of offset excluded simultaneously at every p|d, and take r_1 to be the trivial class. Write
```
G(z) = sum_{d≤z} μ²(d)/φ(d).
```
There are real weights λ_d supported on squarefree d≤z, λ_1=1, with
```
sum_{d,e} λ_d λ_e / lcm(d,e) = 1/G(z),
|λ_d| ≤ d/φ(d).
```
Here is a direct derivation. Define y_r=μ(r)/(φ(r)G(z)) on squarefree r≤z and 0 elsewhere, and set λ_d/d = sum_k μ(k)y_(dk) over dk≤z. Möbius inversion yields sum_{r|d} λ_d/d = y_r (the sum here is over d with r|d). Taking d=1 in the defining formula gives λ_1=1. The quadratic form equals sum_r φ(r)y_r², because gcd(d,e)=sum_{r|d,r|e} φ(r). Substituting the formula for y_r gives 1/G(z). Finally the terms of λ_d share sign μ(d) and have total magnitude bounded by d/φ(d), since the remaining coprime-k sum is at most G(z).

A surviving point makes the divisor sum of weights equal 1. Bounding its indicator by the square of that sum and adding over an interval of length L gives
```
S(L,z) ≤ L/G(z) + (sum_d |λ_d|)² ≤ L/G(z) + z²(1+log z)².
```
In the first inequality every intersection of two excluded residue classes is a single class modulo lcm(d,e), so its integer count differs from L/lcm(d,e) by at most one. In the second, d/φ(d)≤τ(d) for squarefree d and sum_{d≤z} τ(d)≤z(1+log z). Also G(z) is at least the harmonic sum over squarefrees. At least t/4−1 integers up to t are squarefree, since sum_{n≥2}1/n²≤3/4 bounds the union of square-divisor deletions. Partial summation thus gives G(z)≫log z.

Take z=floor(M^(1/3)), increasing it to 37 for bounded small cases if needed. The two windows have length O(M), so the total surviving unwanted offsets are O(M/log M). This first wheel uses at most z new primes. Finally assign a distinct prime **larger than the whole hull and the small prime cap** to each remaining unwanted offset. None of these primes can hit another offset of the hull at the forced residue, so no required site is corrupted. CRT proves existence of one phase for the entire guard system. The phase can be enormous and may have no prime realization: nothing here asserts primality at a required site.

## Explicit nonasymptotic certificate at M=31#

Take z=11,499 and sum the lower approximants floor(10^12/φ(d)) over squarefree d≤z. Their sum is 10,682,509,611,920. The squarefree sum of τ(d) over the same range is 40,539. Consequently at the shortest hull for M=31# the extra-prime budget is at most **78,385,474,157**, including all the small primes selected. This is a sufficient budget with unrestricted sizes, not an optimum. It is strictly below the 122,624,409,629 from the large-guards-only requirement on that shortest hull. The estimate is uniform over the original legal 31-wheel phases.

```js
const z=11499,M=200560490130n,L=2n*M+193n,B=10n**12n;
const F=Array.from({length:z+1},(_,i)=>i),W=new Uint8Array(z+1),S=new Uint8Array(z+1).fill(1);
for(let p=2;p<=z;p++)if(F[p]===p){
 for(let j=p;j<=z;j+=p){F[j]-=F[j]/p;W[j]++;}
 for(let j=p*p;j<=z;j+=p*p)S[j]=0;
}
let g=0n,T=0n;
for(let d=1;d<=z;d++)if(S[d]){g+=B/BigInt(F[d]);T+=1n<<BigInt(W[d]);}
const bound=2n*(L*B/g+T*T)+BigInt(z);
if(g!==10682509611920n||T!==40539n||bound!==78385474157n)throw Error('certificate');
```
