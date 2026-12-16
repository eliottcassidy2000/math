# Near-primorial cost for all-prime admissibility of the mixed Pascal seam

For dyadic b≥8, let G(b) be the least possible largest gap of an all-prime-admissible two-block tuple using the nonwrapping even-site alternating mask first on source letter 1 and the full mask second on source letter 5. The filler and amplitude scale are positive even integers, the filler is a unit modulo 3, and the first left-edge value above the initial value is at depth b. Write P(b+1) for the product of primes through b+1.

**Theorem.** For all sufficiently large dyadic b,
```
P(b+1) ≤ G(b) ≤ P(b+1) exp(O(b^(1/3) log b)).
```
Consequently log G(b)/b→1 by the prime number theorem. The displayed quantitative sandwich does not use a prime number theorem in progressions or a prime gap bound. The earlier [fixed-ratio scale](https://github.com/eliottcassidy2000/math/blob/aecec2bb469aea08a631fe8e21dd0874fe72a951/research/gilbreath-mixed-pascal-seam-exact-all-prime-wheel-scale.md) was sharp only at C=K. Here the relative phase itself is changed with b. As before, admissibility is not a claim that any complete tuple consists of consecutive primes.

## The one exceptional address class

Use unscaled C=1, K=n−2, n=12·2^t, N=n/3, and put m=5n−9, R=n−1. The first b gaps alternate (R,1), with return n per period; the following b gaps equal m. The full block forces every prime p≤b+1 to divide its actual gap mS, regardless of ratio, giving the lower bound. To construct S, include all these primes except 3. Modulo 3 the alternating steps are −1,+1 and the full step is zero, so a common start remains possible. Positive even gaps result since S includes 2. The [first-hit calculation](https://github.com/eliottcassidy2000/math/blob/20881af7cd8963630150a9b01d18cf24f0ce8e5d/research/gilbreath-mixed-pascal-mask-common-first-hit-admissible.md) is in the actual mixed word: the initial value is RS and the first exceedance is 4(n−2)S at depth b.

It remains to identify potential filled wheels p>b+1. Assume p>mN+R (true for the choice of n below), set d=p−b−1, k=b/2, and take the seam as origin. The full block visits m j for 0≤j≤b. The residues missing from that block include −m l for 1≤l≤min(d,N). If the alternating block supplies one of them, then n j=m l+εR+s p for ε=0 or 1, with 0≤j≤k. For a fixed l≤N and ε, its unique s modulo n has a representative 0≤s<n; smaller representatives yield negative j because mN+R<p. Consequently one needs s<n/2.

Write M=m/3, so gcd(M,N)=1. For ε=0, s=3u with 0≤u<N/2. For ε=1, s=s0+3u with 0≤u<N/2 and s0=1 or 2 satisfying s0 p≡−R≡1 modulo 3. Across l=1,…,N, the first option selects a cyclic interval of N/2 residue classes in the coordinate −Mlp⁻¹ modulo N; the second selects a translate of that interval by (R+s0 p)/(3p) modulo N. These two intervals cover all N classes only if the translation is N/2, or equivalently
```
R ≡ (n/2−s0) p  (mod n).
```
s0=2 is impossible by parity. For s0=1 the coefficient n/2−1 is an involutory unit modulo n, and R=−1 modulo n, so the only exceptional class is p≡n/2+1 modulo n.

There is also a sharp restriction on where that exceptional class can cause trouble. In the exceptional case choose the class l assigned to u=N/2−1 in the second interval. The complementary first interval cannot supply it. The second would need s=n/2−2 and hence n j=m l+R+(n/2−2)p≤nb/2. This is impossible if p≥nb/(n−4). Thus only the following higher primes need be included in S:
```
b+1 < p < b+1+N,
or p ≡ n/2+1 (mod n) and b+1+N ≤ p < nb/(n−4).
```
This is a safe superset of the filled wheels, not an exact classification of that subset. All p>2b+1 are harmless by cardinality. For the remaining wheels choose one common origin by CRT.

## Quantitative choice

Choose b^(1/3)≤n<2b^(1/3) on the ladder n=12·2^t. For b≥2048, mN+R<b. The first interval has at most N primes by counting integers. The second contains at most 1+4b/[n(n−4)] candidate integers in its sole class. Their total logarithmic scale is O((n+b/n²)log b)=O(b^(1/3)log b). The extra factor m/3 between S m and P(b+1) costs only O(log b) in the logarithm. No distribution of primes in that class is needed.

## Residue replay

```js
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;};
const rows=[];
for(const b of [512,1024,2048,4096]){
 let n=12;while(n**3<b)n*=2;
 const N=n/3,m=5*n-9,R=n-1;
 if(m*N+R>=b+1)throw Error('setup');
 let scanned=0,hits=0;
 for(let p=b+2;p<=2*b+1;p++)if(prime(p)){
  const d=p-b-1, possible=d<N||(p%n===n/2+1&&(n-4)*p<n*b);
  scanned+=Number(possible);
  let x=0,Z=new Set([0]);
  for(let i=0;i<2*b;i++){x=(x+(i<b?(i%2?1:R):m))%p;Z.add(x);}
  if(Z.size===p){if(!possible)throw Error([b,n,p]);hits++;}
 }
 rows.push([b,n,scanned,hits]);
}
if(JSON.stringify(rows)!=="[[512,12,11,1],[1024,12,18,3],[2048,24,7,1],[4096,24,10,1]]")throw Error(rows);
```
