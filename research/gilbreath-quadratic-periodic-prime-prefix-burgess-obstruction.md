# An unconditional prime-run ceiling on fixed periodic quadratic Gilbreath plateaus

For a fixed nonconstant binary period S of length L, and fixed integers a>0, b, c and δ≠0, consider the sites
```
P_x(i)=x+a i²+b i+c+δ S_i,     i=0,1,...
```
For every ε>0, as x→∞ a prime prefix has length
```
N ≪_{a,b,c,δ,L,ε} x^(1/(2√e)+ε).
```
This is unconditional and does not even require that the indicated primes be consecutive. It applies in particular to each fixed periodic quadratic plateau in the [infinite admissibility construction](https://github.com/eliottcassidy2000/abstract-structures/blob/fdc9b36522b6d3db89ae0eeeb5b3d0522673b248/abstract-concepts/gilbreath-quadratic-binary-site-infinite-admissible-plateaus.md). It does not contradict admissibility or the conditional prime realization of each fixed finite prefix at sufficiently large translations. In contrast to the [conditional arbitrary-switching corridor bound](https://github.com/eliottcassidy2000/math/blob/020d6419d7d14ba582c74ab78831c1e7c4a77d4b/research/littlewood-gilbreath-switching-polynomial-site-corridors.md), this uses both a fixed polynomial shape and periodic access to both rail labels.

## Use the product of the two discriminants

Put Δ_j=b²−4a(x+c+δj) for j=0,1. Setting M=Δ_0−2aδ gives
```
Δ_0 Δ_1 = M²−(2aδ)².
```
The subtraction is nonzero and fixed. For all sufficiently large x, this product lies strictly between (|M|−1)² and |M|², so it is a positive nonsquare. Let χ be the nonprincipal primitive quadratic character coming from its squarefree part, of conductor Q≪x².

Take a prime ℓ∤2aL with χ(ℓ)=−1. Since a prime outside the squarefree part could divide the original product to an even power, do **not** assume both individual symbols must be nonzero. If ℓ divides either discriminant, that branch has a double root modulo ℓ. Otherwise the two nonzero symbols multiply to −1, so exactly one branch has a root. In either case one branch is blocked by this one prime.

For that branch j choose one index r mod L with S_r=j. CRT combines i≡r mod L with its quadratic root mod ℓ, giving 0≤i<Lℓ. This is the precise point where arbitrary switching and periodic switching differ. For large x every site is at least x−O_{a,b,c,δ}(1); the prime ℓ furnished below is o(x). Hence its divisible site is strictly larger than ℓ and composite. A prime prefix cannot contain that index.

## Burgess with the finitely many bad primes excluded

Fix B=2aL. By [Burgess's character-sum theorem](https://academic.oup.com/plms/article-abstract/s3-13/1/524/1531374), for X=Q^(1/4+ε₁) the sum up to X is o(X), uniformly in the quadratic character. The odd part of the quadratic conductor is squarefree; its bounded 2-part is handled by splitting into residue classes modulo 8, on each of which the odd character is a shifted ordinary character sum. The condition (n,B)=1 is handled by finite inclusion–exclusion. The resulting sum is still o(X).

If there is no guard at ℓ≤Y outside B, every such prime has χ(ℓ)=1: zero already supplies a root, and a negative sign supplies a root by the product argument. Let Y=X^(1/u) with 1<u<√e. Every Y-smooth B-coprime integer up to X then has character 1. As Y>√X, the divisibility events for primes in (Y,X] are disjoint on this range. Counting B-coprime multiples and applying the prime harmonic sum gives a nonsmooth proportion log u+o(1) among B-coprime integers. The rounding error is O_B(π(X))=o(X). The twisted sum is therefore at least (φ(B)/B)(1−2 log u+o(1))X, a contradiction. Taking u close to √e and ε₁ small gives a guard of one of the two types by Q^(1/(4√e)+η) for every η>0. For bounded Q, a negative character value can be chosen coprime to B by CRT and a prime factor is negative; the finitely many bounded conductors only change the constant.

Together with Q≪x², choose η small enough to conclude the stated bound. Its exponent is about 0.30327. Equivalently, arbitrarily long prime prefixes on a fixed decorated rail require the translating site height to grow at least as N^(2√e−ε) for every fixed ε>0, with constants depending on the rail and ε.


## Rational pieces with integer sites

The prime-prefix bound is unchanged when the polynomial and decoration pieces have fixed rational coefficients but their sum is always integral on the chosen periodic phases, as in the [all-depth extension](https://github.com/eliottcassidy2000/math/blob/4d0dd57a3ea919b08c340c76f464cbe0dd8d1c32/research/gilbreath-fixed-quadratic-all-depth-all-heights.md). For a fixed common denominator q, perform the discriminant computation on the two integer polynomials qP_j. Exclude primes dividing q along with 2aL (using the integer leading coefficient after clearing). At every remaining prime, the congruence qP_x(i)=0 is equivalent to P_x(i)=0 because the original site on the selected phase is an integer. The proof still detects a divisor of the original site, not of its denominator-cleared multiple. The product stays a fixed nonzero distance below an integer square and its conductor is still O(x²).

## Exact period density for the same guard bank

There is also an exact local density, independent of the Burgess bound. For every prime p≥7 with p∤2aδL, both branches are fully sampled modulo p by any initial Lp indices. Write t=4aδ mod p. The x-classes avoiding p at all these sites are exactly those for which Δ_0 and Δ_0−t are both nonsquares (zero is a square for this test). As x runs mod p, Δ_0 is uniform. The intersection of the two square sets has size (p+1+χ_p(t)+χ_p(−t))/4 by the quadratic-character correlation in the original construction. Their common complement therefore has size
```
(p−3+χ_p(t)+χ_p(−t))/4.
```
For the good primes p≤Y, CRT makes the fraction of translations passing that bank an exact product of these counts divided by p. Its logarithm is −(log 4)·π(Y)+O(log log Y), with fixed omitted primes absorbed into the constant. This prices translations over a whole wheel period with two fully sampled quadratic rails. It is not a least-translation bound; that is why the individual-discriminant argument above is separate.

## Finite check on a depth-five rail

Take a=b=30, c=0, δ=2, and S_i=binom(i,6) mod 2, which has period eight. On all 4,850 odd starts 301≤x<10,000 the following independent scan finds a prime with opposite nonzero discriminant signs and verifies the promised composite at an index <8ℓ. For x=1009, the two-quadratic guard at ℓ=7 finds the composite site 8211 at index 15. The longest prime prefix in this finite scan has nine sites starting from x=461; they are not consecutive primes.

~~~js
const prime=n=>n>=2&&(()=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true})();const mod=(a,p)=>((a%p)+p)%p;
const c=i=>(i&6)===6?1:0, site=(x,i)=>x+30*i*(i+1)+2*c(i);
const wheels=Array.from({length:190},(_,i)=>i+7).filter(prime);
const chi=(x,p)=>{x=mod(x,p);if(!x)return 0;for(let u=1;u<=(p-1)/2;u++)if(u*u%p===x)return 1;return -1};
let peak=[0],pair=0,actual=[0], ex=[];
for(let x=301;x<10000;x+=2){
 let p=wheels.find(p=>chi(900-120*x,p)*chi(660-120*x,p)===-1);
 if(!p)throw Error(x);
 const n=Array.from({length:8*p},(_,i)=>i).find(i=>site(x,i)%p===0);
 if(n===undefined||site(x,n)<=p)throw Error([x,p,n]);
 if(n>peak[0])peak=[n,x,p,site(x,n)];
 let h=0;while(prime(site(x,h)))h++;
 if(h>actual[0])actual=[h,x,p,n];
 pair++;
 if(x===1129||x===1009)ex.push([x,p,n,site(x,n),h]);
}
console.log(JSON.stringify({pair,peak,actual,ex}));
~~~

## Transfer ledger

- [Residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) distinguishes congruence existence from a usable lift. Here a split discriminant only becomes a composite at a known index after imposing the branch's periodic address.
- [March tournament interference experiments](https://github.com/eliottcassidy2000/math/blob/7332242a75ea04d6e4dd05fabca1f7a49b133921/05-knowledge/results/wild_ideas_s116.out) motivate comparing two signed channels rather than their marginals. We use the quadratic sign product exactly; the historical topology analogies are not number-theoretic premises.
- [July binary-form discriminant dictionary](https://github.com/eliottcassidy2000/math/blob/155aa2c595da4792e73d62ba75d22de7156b178d/01-canon/theorems/THM-1800-binary-forms-tournaments-transitivity-dictionary.md) makes a discriminant a named read rather than an unmarked count. Here its square character is a literal local splitting test, not a tournament invariant in the proof.
- [November prime rotation and orbit phases](https://github.com/eliottcassidy2000/math/blob/80cd704e513dd94c662a60a3cac051c4ed05d2e1/05-knowledge/results/packing_hadamard_flatness_20261117/ORBIT_PHASES.md) keeps a cyclic phase while passing to an orbit statistic. Likewise the phase r mod L cannot be dropped when turning a root into a forced composite. The orbit-weight identities do not imply primality.

This bounds actual prime sites on one structured family, not all prime-gap plateaus, and gives no infinite Gilbreath wall proof.
