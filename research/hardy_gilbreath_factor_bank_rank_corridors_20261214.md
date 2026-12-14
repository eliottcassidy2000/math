# Private composite witnesses across arbitrarily many consecutive-prime launches

**Result.** A fixed lookback/lookahead in prime-launch ranks is insufficient for a shared-factor bank restricted to a fixed, admissible menu of trial addresses. In fact there are infinitely many bounded-span true-prime blocks on which every named candidate is composite and has no common factor with any *distinct* odd integer in the entire block and any prescribed fixed padding. This extends [Heraclitus's single-launch physical-radius result](https://github.com/eliottcassidy2000/math/blob/3a9ae16617a50e873bdd3b6057bb8bad22abc7ad/research/heraclitus_gilbreath_fixed_physical_factor_bank_density_20261214.md). It does not show that a fold chooses the obstructed candidates.

Fix a nonempty finite A of positive half-offsets with {0} union 2A admissible, a desired block of m≥2 consecutive primes, a finite cache of positive integers, an integer padding H≥0, and any integer modulus V≥1. There are infinitely many blocks p_1<...<p_m of consecutive primes, with a uniform finite span, with the following properties.

* The raw gaps are multiples of 2V. Every p_i+2a for i<m and a in A is composite and in (p_i,p_(i+1)).
* Each named composite is coprime to the cache and to every distinct odd integer in [p_1−2H,p_m+2H]. In particular, named composites from different launches or different addresses are coprime.

**Construction.** Take k at least the consecutive-tuple threshold for m in [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/167/3/83188/consecutive-primes-in-tuples). Put B=max A. Choose an integer M>2B divisible by 2V and all primes ≤k(1+|A|). Give potential launches the shifts jM for 0≤j<k. Take T=(k−1)M+2B+2H. For each prime ell≤T and each prime divisor ell of a cache entry, choose a residue c modulo ell for which all c+jM+2a (a in A union {0}) are nonzero mod ell. This is possible: when ell divides M the forbidden phases reduce to the single translated menu, and if ell does not divide M then ell>k(1+|A|) and there are too few forbidden phases to exhaust it.

The trial shifts jM+2a with a in A are distinct from each other and all launch shifts. Give each trial shift a different private prime r>T outside the cache and impose c≡−jM−2a mod r. It does not hit any launch shift because their nonzero differences with the trial shift have absolute value ≤T. Let g be the product of these private and earlier primes and let c be a CRT representative. The shifts b_j=c+jM satisfy gcd(g,product b_j)=1. The tuple x+b_j is admissible independently of the CRT: for primes ≤k its shifts coincide, and for primes >k the k shifts cannot exhaust the residues. The cited theorem now supplies a *fixed* m-subset of the b_j whose forms gn+b_j are consecutive primes for infinitely many n. Restrict to large n so each forced divisor is proper. Every positive launch separation is a multiple of M, so each named label before the last launch is in its immediate prime gap. Named labels avoid all primes ≤T and the cache. Their differences with any distinct odd integer of the padded block have absolute value ≤T, so no nontrivial common factor is possible.

**Rank scope.** With m=2r+2, the launch at p_(r+1) and its r neighbors on either side all have certified next primes inside the block. No named label at those 2r+1 launches can witness a nontrivial factor of a distinct named label. This even excludes any distinct odd label in the padded physical block, not only the prescribed menu. It does not exclude a verifier bringing labels from outside the block, copying the same address, or factoring directly. The obstruction forces a whole predetermined admissible menu, not a varying fold-defined hot set. When the candidate menu is not admissible, a small shared wheel prime can obstruct the conclusion itself.

**Implication for Gilbreath.** With half-gap tape h_i=(p_(i+1)−p_i)/2, the construction gives m−1 entries divisible by V, and hence a whole triangle of such entries under absolute differences, of row lengths m−1,m−2,...,1. This persists with a constant span for each fixed m, so even a logarithmic-squared gap cap does not remove the obstruction. On its own that part is also implied by Corollary 4 of the cited paper. [Maynard, Theorem 3.3](https://arxiv.org/abs/1405.2593) separately gives positive lower relative density for any fixed m,V with span at most epsilon log X, without the extra shared-factor restriction. Therefore no bound depending only on the depth and modulus (not the launch scale) can exclude arbitrarily long horizontal zero-color runs on actual primes. This says nothing about confinement at the leading wall, nor about scale-dependent run bounds, and is not a proof of Gilbreath.

**Finite replay.** A={1}, r=1. The consecutive primes are 22871, 22877, 22901, 22907. The three trial labels factor as 22873=89·257, 22879=137·167, 22903=37·619. Their least prime factors are all >21, which independently certifies absence of a shared factor with any distinct odd label at distance ≤42 (any common odd prime divides the half-difference).
```python
from math import isqrt, gcd
def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))
p = [22871, 22877, 22901, 22907]
assert [n for n in range(p[0],p[-1]+1) if prime(n)] == p
for n,a,b in [(22873,89,257),(22879,137,167),(22903,37,619)]:
    assert n == a*b and prime(a) and prime(b) and min(a,b)>21
    assert all(gcd(n,n+2*d)==1 for d in range(-21,22) if d)
```
