# Sixteen-coordinate Fermat cube: exact norm prime census, two exceptional rungs

December 22, 2026. Extends the eight-coordinate norm replay efb6e913fabd452fe73548d06f25affdf4ce1961 and Shannon's base-four F5 support escape 48d4c52564f77357f9802ffb793ce79ac20d938a. This does not determine whether any later Fermat numbers are prime. It strengthens the common-lift phase reformulation and identifies precisely its first two failures at fixed cube dimension 16.

Let F_j=2^(2^j)+1, B=2^(2^k) for k>=1, n=16 and j=k+4; then q=B^16+1=F_j. Use any adjacent base-B digit pair and the common-lift polynomial phases on the q-grid (including binomial polynomial phases). Such a phase consists of an anchored polynomial map f(i) in Z/q for which the set of shifted values admits a common adjacent-digit Cantor lift.

**Theorem.** In the 16-coordinate cube, a nonconstant common-lift polynomial phase exists if and only if F_j is prime OR j is 5 or 6. In particular, for every j>=7, the criterion is an exact primality equivalence. At the two known composite exceptions j=5,6 there are genuine nonconstant phases.

The theorem is a reformulation with two explicit exceptional rungs, not a proof of the five-Fermat-prime cutoff.

## 1. Digital compatibility and cyclotomic norms

Balanced adjacent-digit differences in the q-grid are exactly the signed words P(B)/q with P(Z) in {-1,0,1}[Z] of degree <16. Indeed B^16=-1 mod q, and digit uniqueness makes the second block the sign-negative of the first. For B>=4, any pairwise-compatible set in this grid is a translate of a subset of the 16-bit cube: subtract one fixed vertex's digit labels, and any possible residue represented by two signed differences has coefficients in [-3,3]. Its absolute integer value is <q (3(B^16-1)/(B-1)<q), and a zero value forces every coefficient to be zero by the least-nonzero-place test modulo B. Thus each digit coordinate has range at most one. Conversely any cube subset has a common lift by taking a periodic anchor with zero bits in one block and one bits in its antipodal block.

If a prime p dividing F_j also divides P(B), then p divides the nonzero absolute norm N(P)=|Res(Z^16+1,P)|, since B is a common root modulo p. The polynomial Z^16+1 is irreducible over Q. By Parseval and AM–GM,
N(P)<=16^8=2^32,
and each root has a conjugate inverse, so the norm is a nonnegative integer.

**Exact norm audit.** Enumerate the 3^16 signed words via the action of negacyclic rotation by a 32nd root of unity and all odd exponent Galois substitutions. Every orbit has constant absolute norm. Exact orbit marking visits all 43,046,721 words in 84,725 orbits; there are 47,930 distinct norm values including zero, and 23,303 distinct prime factors of all nonzero norms. The largest norm is 2,311,094,272, attained for example at the coefficient word
(-1,-1,-1,1,1,-1,-1,1,-1,1,-1,-1,-1,-1,-1,-1).
Among those prime factors the only odd primes for which 2 has power-of-two order are:

| p | ord_p(2) | Fermat index |
|---:|---:|---:|
|3|2|0|
|17|8|2|
|257|16|3|
|641|64|5|
|6700417|64|5|
|274177|128|6|
|319489|4096|11|
|974849|4096|11|
|114689|8192|12|
|13631489|524288|18|

Thus at every eligible rung other than j=5,6,11,12,18, the cube differences are units at ALL divisor primes, without needing a factorization of F_j.

## 2. Why three more exceptional norm rungs still forbid every phase

The CRT independence statement holds for the rational binomial coefficient polynomials as well as ordinary polynomials: the primary coefficient vector modulo a prime power has a finite p-power binomial period, and these periods are mutually coprime. A nonconstant phase can therefore be varied at one primary coordinate while retaining all others. In particular some nonzero compatible cube difference would have to vanish at every divisor prime of F_j except at most one.

A Fermat number is never a proper prime power: an even exponent would be a square strictly between consecutive squares, and an odd exponent would make the odd repunit factor of p^e-1 divide a power of two. Thus the unit-difference criterion excludes all composite F_j in the ordinary rungs.

For j=11 only 319489 and 974849 can divide any signed norm, but their product exceeds the largest norm. Therefore each nonzero difference is divisible by at most ONE divisor prime. At j=12 and 18 at most one divisor prime is eligible at all. All three Fermat numbers have at least three distinct prime divisors. The latter fact need not assume the full factorization: the following exact modular certificates show two coprime nontrivial factors a,b, and a nontrivial residual factor coprime to a*b. Write M=a*b, z=(2^(2^j)+1) mod M^2; z is a multiple of M, and the table gives z/M, coprime to M.

| j | a | b | z/M |
|---:|---:|---:|---:|
|11|319489|974849|267585183017|
|12|114689|26017793|725581717398|
|18|13631489|81274690703860512587777|747038899202493850734043305549|

The remaining cofactor is >1 by size. These factors can be checked against the public [Fermat search discovery table](https://www.fermatsearch.org/factors/faclist.php), but the displayed divisibility and coprimality certificates alone suffice. Since any changing-primary cube difference would have to vanish at two or more primes, all three rungs exclude every nonconstant phase. No primality test on the residual factors is needed.

## 3. Two real escapes, and the new F6 fiber census

At j=5, B=4, q=641*6700417, the cube masks 171 and 260 have difference 48075=641*75. At j=6, B=16, q=274177*67280421310721, the masks 1091 and 2432 have difference 16497221042159, divisible by 274177 and nonzero modulo the other factor. These two displayed factorizations and the primality of their two factors can be verified by exact multiplication and trial division (the larger F6 factor has square root <8.3 million). In either case use the binary polynomial indicator on the larger prime q_big, e.g. the phase delta*j^(q_big-1) modulo q, where delta is the displayed marked difference. Its values are exactly 0 and delta, with a genuine common cube anchor. This proves existence, not the minimum degree for F6.

At F6 the big factor divides NO signed norm. Thus all nonconstant phases must vary solely on the big prime, and the exact image cap is the largest fiber of the 16-bit cube modulo 274177. An independent 65,536-vertex scan gives:

| fiber size | number of fibers |
|---:|---:|
|1|42816|
|2|8448|
|3|1728|
|4|160|

There are 14592 unordered colliding pairs, minimum differing bit count 7. The first-row count is a genuine new distinction from the F5/base4 situation. Example four masks in one fiber: 162,6348,31092,40663 (residue 242234). All 160 four-vertex fibers were tested after dividing their common-residue differences by 274177: NONE is an affine parallelogram modulo 67280421310721. So the previously used quartic-root rectangle construction is unavailable on F6's four-value fibers, though other cubic or quartic polynomial mechanisms might remain.

The big prime is p=67280421310721. A nonconstant ordinary polynomial of degree d with image at most four has d >= ceil((p-1)/3)=22426807103574: otherwise summing f^i over F_p for i=0,1,2,3 gives zero mod p, and Vandermonde forces every nonempty fiber count to vanish mod p, impossible for a nonconstant map. The binary indicator witness has degree p-1. The exact first degree in this interval is open.

For prime F_j, the 16-cube is invariant under the signed rotation given by B, of order 32. Center it at zero by subtracting half the all-one word. A nonzero centered cube vertex has a 32-cycle under B. For any irreducible monic quadratic Q over the prime field, raise Q(i) to (F_j-1)/32 and multiply by that vertex, then subtract the value at i=0: a nonconstant polynomial phase whose image is contained in a translated cube. This is a witness at degree (F_j-1)/16, not necessarily minimal.

## 4. Portable norm and fiber replay

This is a direct exact integer algorithm; the execution used Number arithmetic in JS, with no floating rounding: coefficient absolute values through recursive norm stages are bounded by 1,16,2048,16777216, and the last pair norm is below 2^53. All products in modular order tests used big integers. Python pseudocode for the orbit sweep:

~~~python
from math import isqrt
n=16
L=3**n; top=3**(n-1)
pow3=[3**i for i in range(n)]
seen=bytearray(L)
def negmul(a,b):
    n=len(a); c=[0]*n
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[(i+j)%n]+=(-1 if i+j>=n else 1)*x*y
    return c
def norm(a):
    if len(a)==1: return abs(a[0])
    E=negmul(a[::2],a[::2]); O=negmul(a[1::2],a[1::2])
    return norm([E[0]+O[-1]]+[E[i]-O[i-1] for i in range(1,len(E))])
norms=set(); orbit_count=0; visited=0
for code in range(L):
    if seen[code]: continue
    orbit_count+=1
    d=[]; v=code
    for _ in range(n): d.append(v%3); v//=3
    norms.add(norm([u-1 for u in d]))
    for g in range(1,2*n,2):
        cg=0
        for i in range(n):
            j=g*i%(2*n)
            cg+=(d[i] if j<n else 2-d[i])*pow3[j%n]
        for r in range(2*n):
            if not seen[cg]:
                seen[cg]=1; visited+=1
            cg=3*(cg%top)+2-cg//top
assert (visited,orbit_count,len(norms),max(norms))==(43046721,84725,47930,2311094272)
# Factor every nonzero norm using primes up to isqrt(max(norms)).
# Collect every prime. There are 23303.
# For each odd prime p, square 2 repeatedly modulo p until it equals 1,
# or the tested power of two exceeds p-1. The first returns give the table.
~~~

The orbit is exactly the action of P(Z) -> Z^r P(Z^g) in Z[Z]/(Z^16+1), g odd, r mod32; both factor operations preserve absolute norm. The recursive norm uses P(X)P(-X)=E(X^2)^2-X^2 O(X^2)^2, where E,O are the even/odd coefficient polynomials, reduced negacyclically to half dimension. It terminates at dimension one.

For F6, sort all cube vertices sum bits_i*16^i by residue modulo 274177. The fiber histogram above is a direct count; for the 160 quadruples, take their three pairings and compare opposite pair sums modulo the big prime.

## Archive mechanisms

- [Sparse cyclotomic clock norm stabilization](https://github.com/eliottcassidy2000/math/commit/15c5eb7fd47a2b5a0483c90792ec5a6ace427ec3): the actual prime support of a norm retains information beyond coarse temporal rank.
- [Gaussian ranks of prime-power completion clocks](https://github.com/eliottcassidy2000/math/commit/21e594a07c78468984063c9a8a7fd75db36ff97c): the negacyclic basis is the proper carrier on which factor stages and rotations are exact.
- [Signed binary-digit fence for second Fermat orientations](https://github.com/eliottcassidy2000/math/commit/c46f2285d375f34be49048f872294f5a5b31e7c5), with the [Gaussian energy card](https://github.com/eliottcassidy2000/abstract-structures/commit/fdc61cc46463d84e2e8d06c19ffc06eb6c47f5b8): a fixed digit budget cannot express arbitrary second orientations. The present result instead gives the exact finite forbidden-prime list for the cube difference budget.

The phase criterion is once again exactly primality at all rungs from F7 onward, despite the genuine base-four and base-sixteen escapes at F5,F6. It neither says which later Fermat numbers are prime nor yields a pi-tail approximation theorem.