# The start cutoff removes the block entropy loss for deep unit-invariant packets

**PROVED, restricted block model for Erdős #25. The unrestricted deterministic problem is OPEN.** This follows up [the random block phase lemma](erdos25_random_block_phase_entropy_erdos_20261211.md), with a new estimate that uses the actual activation rule of [Conjectures.io #25](https://conjectures.io/problems/erdos25-erdos-25).

## Conductor-sensitive bound

For a finite block of distinct moduli, let \(D\ge2\) be the smallest modulus and \(P\) their lcm. Take the multiples template (or every class translated by a common constant). Its full mask \(f\) on \(\mathbb Z/P\mathbb Z\) is invariant under units, after recentering in the translated case. Let \(b\) be its mean, and \(E_d\) the total Fourier energy of its characters of exact conductor \(d\mid P\) with normalized coefficients. Set
\[
 B = \sum_{1<d\mid P}\frac{d}{\varphi(d)}E_d
 \ \le\ \frac{P}{\varphi(P)} b(1-b).
\]
Translate by a phase \(s\) uniform modulo \(P\). Write \(V_{s,N}\) for the number of positive \(n\le N\) satisfying a shifted progression in this block **whose modulus is at most \(n\)**. The same argument allows arbitrary later starts. Then
\[
 \mathbb E_s\sup_{N\ge1} V_{s,N}/N
 \ \le\ 2b+\sqrt{8B/D}.
\]
In particular the maximal cost is \(O(b)\) if \(Db\ge P/\varphi(P)\). More generally, a sequence of these blocks with distinct moduli across blocks and \(\sum_j(b_j+\sqrt{B_j/D_j})<\infty\) has a.s. natural density equal to its realized full profinite union mass. No independence or joint translation invariance of its phases is needed. Its complement therefore has logarithmic density as well.

**Proof.** For the full mask average \(A_N(s)=N^{-1}\sum_{n=1}^N f(s+n)\), Parseval in the uniform phase gives its variance. The units act transitively on the characters of any one exact conductor \(d\), so each such Fourier coefficient has squared magnitude \(E_d/\varphi(d)\). Recentring only changes their phases. With \(K_N(x)=N^{-1}\sum_{n=1}^N e^{2\pi i nx}\) and \(r=N\bmod d\), exact finite orthogonality gives
\[
 \sum_{u=1}^{d-1}|K_N(u/d)|^2
  =\frac{r(d-r)}{N^2}\le \frac dN.
\]
Indeed complete periods cancel at the nontrivial characters; the \(r\) remaining indices have distinct residues, so the complete character sum contributes \(dr\), and the trivial character takes away \(r^2\). Restriction to the primitive characters only decreases this bound. Thus \(\mathbb E_s |A_N-b|^2\le B/N\).

The delayed count vanishes for \(N<D\). For \(N\ge D\), round up to the next \(N_k=2^kD\). Monotonicity of counts and domination by the full mask give \(V_{s,N}/N\le2 A_{N_k}(s)\). The mean of the supremum of \(|A_{N_k}-b|\) is bounded by the square root of the sum of its mean squares, at most \(\sqrt{2B/D}\). This proves the maximal bound. The eventual density of every finite block union is unchanged by its finite delays. Tonelli makes the sum of the delayed block maxima finite a.s., so the delayed tail averages tend uniformly to zero as the number of retained blocks increases. Haar continuity for their full templates identifies the limit.

The conductor argument also applies to any block mask if each block gets a uniform unit dilation as well as a uniform phase, independent *within that block*: averaging the coefficient locations over units gives the same variance formula. For the multiples templates no random dilation is necessary.

## A strict improvement over the entropy criterion

Let \(\rho_L=\Pr(\operatorname{Pois}(L)\ge 2L)\), and use
\[
 m_L=\left\lceil\frac{1}{L^2\rho_L}\right\rceil
\]
finite blocks at each integer \(L\ge2\). For each block, choose a fresh alphabet of primes above an arbitrarily large \(R\) and stop when \(L\le\lambda=\sum 1/p\le L+1/R\). Take all products of \(2L\) distinct alphabet primes. Then \(b=\Pr(S\ge2L)\) for the sum \(S\) of independent Bernoulli variables of means \(1/p\). We can ensure \(\rho_L/2\le b\le2\rho_L\) uniformly over the \(m_L\) blocks. For completeness, couple each Bernoulli of mean \(r\) to a Poisson of mean \(r\): threshold the latter at 1 (multiple arrivals cost at most \(r^2/2\)), then add whatever extra success probability is needed (at most \(r^2/2\)). The sum of error probabilities is at most \((L+1)/R\). The Poisson sum of mean \(\lambda\) couples to one of mean \(L\) by a Poisson increment of mean at most \(1/R\). Take \(R\) large enough that the combined error is below \(\rho_L/2\).

Also \(D\ge R^{2L}\) while \(P/\varphi(P)\le e^{2(L+1)}\), so we may ensure \(Db\ge P/\varphi(P)\). The sum of the \(b\)'s is finite, because \(m_L\rho_L\le L^{-2}+\rho_L\) and \(\rho_L\le\exp(-(2\log2-1)L)\) by the Poisson generating function. But the sum of the \(b\log(1/b)\)'s diverges: the total at level \(L\) is at least a constant times \(L^{-2}L=1/L\) for all large \(L\). The reciprocal sum of the moduli still diverges: for each block it is at least \((L-1)^{2L}/(2L)!\), by sequentially selecting distinct primes with at most \(2L/R\le1\) reciprocal weight excluded. Thus the delayed variance theorem covers blocks missed by both earlier tests. As before, even one shared uniform \(T\) with phases \(\lfloor P_j T\rfloor\) is allowed; for coprime block periods the joint phase law need not be translation invariant.

## Exact replay

The variance inequality for the full-mask averages was replayed on 750 divisor-subset masks and 46,278 mask–length pairs. Repeated masks from redundant subsets were retained. Integer Ramanujan sums give \(P^2 E_d=\sum_{x,y}f(x)f(y)c_d(x-y)\) with no floating-point Fourier arithmetic.

~~~python
from fractions import Fraction
from math import gcd

def div(n):
    return [d for d in range(1,n+1) if n % d == 0]

def mu(n):
    out, p = 1, 2
    while p*p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            out = -out
        p += 1
    return -out if n > 1 else out

masks = checks = 0
for P in [6,10,12,15,18,20,24,30,36,42]:
    ds = div(P)[1:]
    weights = {d: Fraction(d, sum(gcd(i,d)==1 for i in range(1,d+1)))
               for d in ds}
    c = {d: [sum(e*mu(d//e) for e in div(gcd(d,t))) for t in range(P)]
         for d in ds}
    for w in range(1,1 << len(ds)):
        f = [int(any((w >> i)&1 and s % d == 0 for i,d in enumerate(ds)))
             for s in range(P)]
        ac = [sum(f[s]*f[(s+t)%P] for s in range(P)) for t in range(P)]
        B_scaled = sum(weights[d]*sum(a*v for a,v in zip(ac,c[d])) for d in ds)
        hist = [0]*P
        for N in range(1,2*P+1):
            hist = [a+f[(s+N)%P] for s,a in enumerate(hist)]
            assert P*sum(a*a for a in hist) - (N*sum(f))**2 <= N*B_scaled
            checks += 1
        masks += 1
assert (masks,checks) == (750,46278)
~~~

**Remaining test.** When the full mask lacks unit symmetry, the energy within one conductor can concentrate near a few low frequencies. The identity above shows precisely what an arbitrary-residue proof needs to replace the symmetry with: a bound for its *actual* spectral mass weighted by the geometric cutoff kernels. Even for unit symmetry, the condition \(Db\ge P/\varphi(P)\) is sufficient, not proved necessary.

**Archive routes, not proof inputs:** the [prime/composite tournament comparison](https://github.com/eliottcassidy2000/math/commit/c0d7a56347a8fefdb2188a562404cba9a793d360) suggested not treating all primitive frequencies as one class across different conductors; the [sixth-root covering quotient](https://github.com/eliottcassidy2000/math/commit/b2849466d4a750a087ce49b87868e6166cce14b4) suggested passing to the actual cyclic action before comparing gaps; the [travelling Fourier-ridge correction](https://github.com/eliottcassidy2000/math/commit/0723b98442980047ed59ad7a78480d9538f0c09e) suggested retaining weighted spectral mass rather than trusting an unweighted Parseval norm.
