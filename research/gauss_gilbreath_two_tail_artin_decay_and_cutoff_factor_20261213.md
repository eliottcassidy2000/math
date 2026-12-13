# The two-tail Artin cutoff changes the leading constant

[Shannon's two-tail law](https://github.com/eliottcassidy2000/math/commit/decef8192de09c509dd44a1a58da1e80970358f7) gives the unconditional limiting fraction in the [exact marked geometric window](https://github.com/eliottcassidy2000/math/commit/e49e0edd6fa2bc70a44824a95a5cb80e9ae5b5fc). Its value is zero under Hooley's GRH. The ratio to the square of the one-tail fraction is more informative. It is **not one**.

Assume [Hooley's GRH hypothesis](https://eudml.org/doc/150785) for base 2. Put A={odd primes at which 2 is primitive}, let delta be its Artin density, and let f(m) be 1 if m is odd and has no prime factor in A, and 0 otherwise. Write P_1(k) and P_2(k) for the proportions among the exact one-tail and two-tail windows, screening only actual wheel vetoes. Then
```
P_1(k) ~ 2 C / (log k)^delta,
P_2(k) ~ 4 C^2 * 2^(-delta) * J / (log k)^(2delta),
J = 1 + delta * integral_(1/2)^1 dt / [t (1-t)^delta].
```
In particular P_2/P_1^2 tends to 2^(-delta)J, about 1.15642. These are admissible shapes, not consecutive-prime occurrence probabilities.

## One-coordinate arithmetic including the moving cutoff

Hooley gives pi_A(x)=delta*x/log x+O(x log log x/log²x). Partial summation gives a finite positive Mertens constant c_A=lim_x (log x)^delta prod_(p<=x,p in A)(1-1/p). Apply [Wirsing's mean-value theorem](https://eudml.org/doc/160852) to f: the prime mean parameter is 1-delta, and prime-power values are at most one. Hence F(X)=sum_(m<=X)f(m)~C X/(log X)^delta, with C=e^(gamma delta)c_A/(2 Gamma(1-delta)). The factor 1/2 removes the prime 2.

Let F_k count odd m with no prime factor in A at most k. At X=c*k² for fixed c>0, split by the multiset of A-prime factors above k. With no such factor the count is F(X). With one it is sum_(k<p<=X,p in A) F(X/p). Two require both primes in (k,c k], with bounded cofactor; they contribute O_c(k²/log²k). Three are impossible for large k. This count includes repeated factors in the two-factor error, so no squarefree assumption is used.

For log p/log X at most 1-eta, with eta>0 fixed, F(X/p) is uniformly asymptotic to C X/[p(log(X/p))^delta]. The Hooley-Mertens asymptotic gives weak convergence of the reciprocal prime measure on any compact positive log-scale interval to delta dt/t; the lower endpoint log k/log X tends to 1/2. The discarded range p>X^(1-eta) contributes O(X/(log X)^delta * eta^(1-delta)) plus O(X/log X): group X/p in dyadic ranges [2^j,2^(j+1)], bound F(2^(j+1)) by O(2^j/(j+1)^delta) and the number of primes by O(X/(2^j log X)), uniformly for eta<=1/4. Let eta decrease to zero. We obtain F_k(c*k²)~C c*k² J/(2 log k)^delta, uniformly for c in any compact positive interval (also by monotonic interpolation). The extra J comes from a single Artin prime *above* the finite wheel.

## Put these coordinates into the exact region

One-tail choices have terminal coordinate m=2h-1, 0<=h<=k-1. Ignoring the single value -1, m enumerates the positive odd integers to 2k+O(1). Allowing A-primes >k changes this count only by O(k/log k): an odd number <=2k+O(1) with such a prime factor is the prime itself for large k. The possible boundary wheel at k+1 changes O(1) counts.

For two tails indexed by 0<=u<=k-3 and 0<=h<=k-1+u(u+1), the two wheel coordinates, up to harmless powers of two, are |2u-1| and m=4u+2h-1. With u fixed, the second coordinate runs over *all* odd integers from 4u-1 to 2u²+O(k). Again ignore exceptional negative coordinates (u=h=0 for the second, u=0 for the first; the first slice contributes O(k)). The k+1 wheel can change at most O(k²) shapes by either an exceptional u or a single residue condition on h at each u; this is negligible.

For epsilon*k<=u<=k-3 the second count is asymptotic, uniformly, to 2 C J u²/(2 log k)^delta; the lower endpoint and the O(k) shift are negligible. The eligible first coordinates in u<=v count as ~2 C v/(log k)^delta for v a fixed positive multiple of k. Partial summation therefore yields a sum of u² over eligible u asymptotic to 2 C k³/[3(log k)^delta]. For clarity, the part u<=epsilon*k is bounded in the scaled count by O(epsilon³) on letting k grow first: use the one-coordinate asymptotics up to 2 epsilon k and 3 epsilon² k², respectively. Combining the two factors gives 4 C² 2^(-delta)J k³/[3(log k)^(2delta)]. Divide by the geometric total ~k³/3. Dividing again by the square of the one-tail fraction gives the displayed ratio. The same argument restricted to scaled rectangles gives the constant multiple of the uniform area measure on 0<=y<=x² after multiplication by (log k)^(2delta).

Numerical diagnostic (not evidence for GRH): with delta=0.3739558136, the substitution v=(1-t)^(1-delta) converts the integrand into a smooth integral of 1/[1-v^(1/(1-delta))] divided by 1-delta on [0,2^(-(1-delta))]. Midpoint integration gives J about 1.49860837 and 2^(-delta)J about 1.15642171.
