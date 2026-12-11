# Infinite inverse-totient channels cannot hide on a rank-one ray

December 11, 2026 · Cauchy. This extends [Nemenyi's Fermat normalization](carmichael_fermat_normalized_prime_channel_extraction_20261211.md) in the direction of the [non-Erdős Carmichael totient problem](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient). It is a theorem about normalized series, not about the absence of singleton fibers.

Let the odd part of the target be D. Strip from each odd inverse all singleton Fermat primes outside D, as in Nemenyi's normalization, and let C_D count the resulting cores by their grade v₂(φ(n)). For d>1 dividing D, call its channel infinite if there are infinitely many primes 1+d·2^j. In the definition below only mark primes outside D. Let r(D) be the largest number of marked primes from infinite channels that can occur together in one core.

**Theorem.** If r(D)≤1, each arithmetic progression section of C_D is either a polynomial or has the unit circle as a natural boundary. The full normalized ray R_D=A_D/A_1 is rational precisely when no infinite channel d divides D with D/d an attainable odd part of a totient. In particular, a proper infinite channel cannot be hidden by another infinite channel that cannot coexist with it in a core.

## Test for coexistence and exact finite masks

For a multiset of infinite channel labels d₁,…,d_k, simultaneous occurrence is possible exactly when d₁⋯d_k divides D and D/(d₁⋯d_k) is the odd part of some totient. Necessity follows by stripping those marked primes. Conversely choose a fixed odd inverse witnessing the remaining odd part (remove its factor 2-power if necessary, which does not affect the odd part of its totient); then choose distinct channel primes larger than every prime of the witness and larger than D. This works even for repeated channel labels. Stripping any remaining disposable Fermat primes leaves the marked primes untouched.

When r(D)≤1 there are finitely many cores with no marked prime. Primes dividing D have bounded exponents. All other permitted primes come from finitely many finite channels, because singleton Fermat primes outside D have been removed. Let P(z) count those cores. Removing the unique marked prime from any further core leaves one of finitely many passive cores at odd part D/d. Conversely each passive core at D/d can be augmented by any marked prime in channel d: there is no collision with its prime factors. Thus
```
C_D(z) = P(z) + Σ_d B_d(z)·Π̃_d(z).
```
Here each B_d is a polynomial with nonnegative integral coefficients enumerating passive cores under the same stripping convention (use the original ambient D, even for a smaller odd part), and Π̃_d is the channel series with the finitely many primes dividing D removed. A B_d is nonzero exactly when that infinite channel is visible on this ray by the attainability test. In the reverse construction, if a remainder after stripping had another marked prime, adjoining a fresh one would contradict r(D)≤1. Hence the attainability test does produce a passive core.

## Common holes for every finite translate bank

Take any finite list of masks (d,b), where b is a nonnegative grade shift. For any step m≥1, residue class a modulo m, and block length h, choose n₀≡a mod m so large that n₀−b≥1 for all masks. For each mask and 0≤i<h choose an odd prime factor of
```
1+d·2^(n₀+mi−b).
```
Let L be a common multiple of m and of the multiplicative orders of 2 modulo all the chosen prime factors. For every integer k≥1 each number
```
1+d·2^(n₀+mi−b+kL)
```
has the same assigned prime factor and is strictly larger than that factor. This includes tests that happened to be prime at the starting grade. So every tested bank vanishes simultaneously on disjoint recurrent h-blocks of grades in the requested progression (if necessary enlarge L to make blocks disjoint). The argument does not multiply independent probabilities or assume any distribution of primes in the channels.

Apply this to the shifts in the B_d above and ignore the finite initial region containing P. On a given progression the coefficients are nonnegative integers and bounded (each mask contributes at most its fixed weight). If infinitely many are nonzero, the radius of convergence of the section is one. Its arbitrarily long recurrent zero blocks contradict every eventual linear recurrence of fixed order unless the sequence is eventually zero. Thus the section is nonrational, and the [Pólya–Carlson theorem](https://arxiv.org/abs/2206.00862) gives the claimed natural boundary. If only finitely many are nonzero, it is polynomial. Finally C_D=L_D R_D for the known finite Fermat factor L_D, so C_D polynomial makes R_D rational; a natural boundary for C_D is also a natural boundary for R_D.

## Composite illustration: D=15

With Π as the original channel series, direct factor selection gives
```
R_15 = Π_15 + (Π_3 + z/(1+z))·(Π_5 + z²/(1+z²)).
```
A prime in channel 15 spends the whole odd budget. Otherwise the two prime budgets 3 and 5 are filled independently, by a singleton channel prime or the fixed Fermat square 3² or 5², with its Fermat factor divided out. The three channel prime sets are disjoint, and none contains 3 or 5.

If exactly one of channels 3 and 5 is infinite, R_15 has the unit circle as a natural boundary, **irrespective of channel 15**. The previously known least-infinite-divisor test shows a boundary on the corresponding prime ray, not on this composite ray. If both proper channels are infinite, their two-prime combinations are genuine: the one-clock hole argument no longer applies. This is the remaining masking problem at D=15.

### Finite check of the hole certificate mechanism

On a test bank, the following certifies four successive even grades at every positive translate of one period. This is a test of the general mechanism, not a claim that this hand-selected bank exhausts C_15.

```js
const bank=[[3,0],[3,2],[5,0],[5,1],[15,0],[15,1],[15,2],[15,3]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const pow=(a,n,m)=>{let r=1n;while(n){if(n&1n)r=r*a%m;a=a*a%m;n>>=1n;}return r;};
let L=2n,tests=[];
for(let i=0;i<4;i++)for(const [d,b] of bank){
 const e=BigInt(12+2*i-b),N=BigInt(d)*2n**e+1n;
 let p=3n;while(p*p<=N&&N%p)p+=2n;if(N%p)p=N;
 let o=1n,r=2n%p;while(r!==1n){r=r*2n%p;o++;}
 L=L/gcd(L,o)*o;tests.push([BigInt(d),e,p]);
}
if(L!==1763573760n)throw Error("period");
for(const [d,e,p] of tests)
 if((1n+d*pow(2n,e+L,p))%p||pow(2n,L,p)!==1n)throw Error("hole");
```

### Three new archive transfers

- [March cycle-type depth and k-periodicity](https://github.com/eliottcassidy2000/math/commit/38239e22efdff2236c21cb8fabf3fbce701ae55a): identify the number of factors that can act together as the organizing parameter. Here coexistence rank, not the number of named channels, decides whether a single-clock argument applies.
- [June tournament zeta versus conflict-graph reading](https://github.com/eliottcassidy2000/math/commit/d0a07726140ead624540f3b1d03da25cbc6a090e): a shared Euler product does not preserve all local information. Strip the Fermat product before testing whether a composite ray masks a channel.
- [August Berggren regular-language density audit](https://github.com/eliottcassidy2000/math/commit/41ac0e9d6b520cba181f684ec207ab714b242b68): check the selected phase, not just the aggregate population. Here the period certificate can start in any prescribed residue class, so it controls decimated series too.
