# The macroscopic prime-rail read is a faithful profinite registry

Let Q tend to infinity through powers of two, L=2^J with J tending to infinity and log L <= c sqrt(log Q) for sufficiently small absolute c, and M=LQ. Consider the primes p>sqrt(M) dividing the gcd of proper binomial coefficients with lower indices divisible by Q. Mark each by
```
a=floor(M/p),   z=p/M,   u=(M-a p)/Q,
```
and assign weight log(p)/Q. If J tends profinitely to j in the profinite integers, the resulting marked measures on (0,1] x [0,1] converge vaguely to
```
sum_{a>=1 odd} delta_(1/a)(dz) * (1/a) 1_{0<u<1/v_a(j)} du,
v_a(j) the least positive inverse of 2^j mod a (v_1=1).
```
The unmarked measure on z alone already determines j; the u-coordinate reads the local width profile. Conversely these macroscopic measures converge only if the exponents J do converge profinitely. Every profinite phase occurs as a limit within the uniform window. These are locally finite measures; unconditional total mass need not stay bounded. No statement about the existence of new Fermat primes is used.

## Rail counts, local limits, and reconstruction

Hadamard's interval gives the exact rail of odd candidates p for each a: r=M-a p is positive and r <= (Q-a)/v_a. Thus at fixed a it shrinks spatially to z=1/a as L grows, but remains a macroscopic interval in u of length approaching 1/v_a. For a fixed subinterval of u, its p interval has length Q/a times its length, clipped at the rail endpoint. The zero-free-region PNT for the Chebyshev theta function gives its weighted mass after division by Q with error O(L exp(-c_0 sqrt(log Q))) for fixed a; the same estimate applies uniformly to all subintervals in any fixed finite rail set. Above any positive z only finitely many a can contribute, so this proves the vague limit. It also applies to continuous test functions by interval approximation.

The unmarked weight at z=1/a is exactly 1/(a v_a). This separates the different integers v_a. To recover j modulo n use a=2^n-1 for n>=2: doubling has exact order n there. Thus equality of limiting measures forces equality of every j mod n, and the map from phases is continuous because each coordinate depends on a finite residue. Compactness of the profinite integers gives the converse convergence claim by taking limits on subsequences. To realize any phase, choose increasing integers J_m in its residue class modulo m! and then take Q sufficiently large at each m to satisfy the uniform window.

The decoder has a uniform finite resolution as well. Put a=2^n-1 with n<=c_1 sqrt(log Q), use the labelled rail, and allow log L<=c_2 sqrt(log Q), with c_1,c_2 sufficiently small. All its candidates lie above sqrt(M); using theta rather than the unweighted count gives measured mass
```
(1-a/Q)/(a v_a) + O(L exp(-c'_0 sqrt(log Q))).
```
For adjacent possible v the main values are separated by >=const/a³. Taking 3 c_1 log 2+c_2<c'_0 makes the error smaller than half that separation, so the prime read uniquely identifies J mod n. This is an information statement about the interval measure, not an algorithm to discover a hidden exponent when M and Q are already known.

## The locked packet at phase zero

When J is a multiple of lcm(1,...,T), every odd a<=T has v_a=1. Restrict to these rails with T tending to infinity, T=O(log log Q), under the stated uniform window. After normalization by their own total mass, the two coordinates log(M/p)/log T and u converge jointly to independent uniform [0,1] variables. Indeed (log Q)/Q times the *count* is asymptotic on each u subinterval to its length times 1/a with a summable total uniform error over a<=T (or use the theta weights directly); summing over odd a<=T^t gives (t/2) log T+O(1). And log(M/p)=log a+o(1) uniformly on the packet. This is a property of the locked subpacket, not a claim about the possibly larger mass from other rails.

Archive prompts: the iterated/full profinite Rule 30 boundary (ad1ad9b9), Fueter–Pólya cusp widths (109c2ee9), and the typed Hall transport cone (fffc3e36). They suggested reading the vanishing intervals as a marked registry rather than normalizing away the infinite collection of small rails.
