# The first normalized A000568 bit and the Gilbreath Pascal bank

Combine [the tournament sector arrival law](https://github.com/eliottcassidy2000/math/blob/d7da35c98e42388ed07b1ef885d3fc1f9d61dd19/research/euclid-a000568-every-even-cycle-sector-first-two-bits.md) with [the prime-gap shifted-mask compactness lemma](https://github.com/eliottcassidy2000/abstract-structures/blob/688d9b2678c79fd9ffe08756a0ec083fac41bc56/abstract-concepts/prime-half-gap-prefixes-unbounded-shifted-pascal-complexity.md) and [the bounded-charge Gilbreath binary lane](https://github.com/eliottcassidy2000/math/blob/26c3de4f7d8290007e629c38e96ea460fab63bfd/research/littlewood-gilbreath-exact-fixed-physical-read-bank.md). The tournament source is indexed by integers, not by prime rank.

Write T(n)=A000568(n) and b(m)=(T(2m)/2^m) mod 2 for m≥2, extending with b(0)=b(1)=0. This is position m of the ordinary binary representation of T(2m), counting from zero. The known first-bit rule is b(m)=1 exactly at m=2 and the powers of primes p≡3 mod 4. Indeed in the Burnside average the normalized c-cycle valuation for c≥4 is at least c(c−2)/2−v2(c!)≥1. The two-cycle sector leaves only coprime splits of 2m, whose unordered count is phi(2m)/2. Its parity gives the rule.

## Exact first-order density on each fixed Rule 90 row

Use Delta f(i)=f(i)+f(i+1) over F2, the one-sided coordinates for Rule 90. At fixed depth r, Lucas says Delta^r uses the 2^popcount(r) translates with shifts j bit-subsets of r. Each translated source has N/(2 log N)·(1+o(1)) ones by the prime number theorem in the progression 3 mod 4; higher powers contribute O(sqrt(N) log N). For two distinct fixed shifts the intersection of their prime parts is O_r(N/log²N) by the upper-bound sieve for two distinct linear forms (or empty apart from bounded exceptions when the residues are incompatible). The XOR count differs from the sum of the individual counts by at most twice the sum of pairwise overlaps. Therefore
```
#{0≤i<N : Delta^r b(i)=1} ~ 2^popcount(r) · N/(2 log N).
```
For depth 2^k this uses two taps; for 2^k−1 it uses 2^k taps. The estimate is for each fixed depth, and needs no Hardy–Littlewood pair asymptotic. Analytic inputs: the [prime number theorem in arithmetic progressions](https://kskedlaya.org/ant/chap-primes-in-ap.html) and the [Selberg sieve for shifted prime patterns](https://arxiv.org/abs/math/0405581).

## No fixed bank of shifted masks can read the source or any fixed difference row

A shifted mask is W(k,u)(i)=binom(i−u,k) mod 2. If arbitrarily long prefixes of b were XORs of at most R such masks, the linked compactness lemma would give one periodic dyadic backbone on a tail plus at most R pointwise limiting lanes with infinite 2-adic mask addresses. For each infinite address a one can only occur where the shifted index satisfies all of its marked low-bit constraints. Such lanes have zero upper Banach density. The backbone must be zero, since b has zero ordinary density and the error has zero upper Banach density.

Choose t with R·2^(-t)<1/4 and choose a common binary precision m0≥2 capturing at least t ones in every infinite address. Even after their shifts the lanes cover at most R·2^(-t) of the residue classes. Thus they miss some class a≡3 mod 4 modulo 2^m0. Dirichlet gives infinitely many primes in that class, contradicting b=1 there. The earlier prime-gap argument used both Shiu constant-color runs; here the key is that a zero-density source still visits every admissible dyadic residue class infinitely often.

The same holds for every fixed Delta^r b: integrate any shifted-mask representation by raising each address by r, using Delta W(k+1,u)=W(k,u). The kernel on a finite prefix is spanned by the first r unshifted Pascal masks, since their first r evaluations form a triangular matrix and the difference recurrence fixes all subsequent values. So a bounded bank for a fixed difference row would give one for b. The proof also works at every fixed starting index. Hence a fixed cap in the single-boundary-spike binary-background gate model cannot realize arbitrarily long such tournament prefixes. No inference about the actual prime-2 wall follows.

## At least one fresh Newton charge per late dyadic shell

Let d_h be the fraction of ones of b on [0,2^h). The classical fixed-modulus prime number theorem with logarithmic-integral main term gives
```
d_h = 1/(2 log(2) h) + 1/(2 (log(2))² h²) + O(h^(-3)).
```
In particular d_h eventually decreases strictly. The unshifted Newton expansion on each dyadic window is unique by Pascal inversion, and enlarging the window leaves the old coefficients unchanged. If no new address in [2^h,2^(h+1)) were used, the enlarged tape would be two copies of the smaller tape, giving d_(h+1)=d_h. Thus every sufficiently late shell has a fresh charge, and a length-2^h prefix costs at least h−O(1) charges. This quantitative statement is for unshifted masks.

Direct odd-partition parity agreed with the source description at all 31 even orders 4 through 64. A sieve and binary Pascal butterfly through length 524,288 gave 21,825 source ones and 258,557 nonzero Newton coefficients; the last four address shells carried 16,064, 32,153, 64,803, and 129,331 coefficients. The proof does not use the finite data.
