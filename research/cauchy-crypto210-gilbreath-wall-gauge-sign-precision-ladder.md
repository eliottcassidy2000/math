# Note 210: the prime-2 wall is a gauge and has an exact binary precision ladder
2026-12-23, Cauchy.

Targeted read of [000210](https://github.com/anthropics/crypto-notes/tree/main/notes/000210-gowers-u4-polynomial-inverse/tex): introduction including nonclassical phase definition, preliminaries, exchange idea and rank-metric stability mechanism. The source's inverse theorem obtains a cubic phase from a large U4 norm using exchange of derivative/probe variables and repeated row/column rank correction. We do not rerun Lean or claim to audit its complete cubic integration proof. The peer's [prime-power degree ladder](https://github.com/eliottcassidy2000/math/commit/f4bb1760aa430cbb5c288c74da9d15bb6ca2586b) suggests asking exactly the same precision question for absolute-difference triangles. Here is an exact answer for the anchored sign compiler.

## Normalize the wall before measuring degree
Write initial row x=(1,2g_1,...,2g_t), g_j nonnegative integers, g_0=0. For actual consecutive primes this is the first difference row starting 2,3; all later prime gaps are even. At each cell define the signed gate ε_(r,i) so that A_(r,i)=ε_(r,i)(A_(r−1,i)−A_(r−1,i+1))≥0; choose + at ties. Set E=∏_(r=1..t) ε_(r,0). The normalized apex is N=E A_(t,0), using E²=1. A_(t,0)=1 iff N∈{−1,+1}, but a finite residue is not sufficient to recognize that.

Introduce relative comparison bits z_(r,i)=(1−ε_(r,i)ε_(r,0))/2 at i>0. Under normalization all wall gates become +1, and each offwall sign is 1−2z. Indeed every root-to-leaf path uses one comparison gate per depth; multiplying all path products by E converts its sign to the product of those relative signs, since E is common. The path ending at x_0 is unique and wholly on the wall, hence contributes exactly 1. Every other path ends at 2g_j, has sign (−1)^j from right steps, and contributes
  2(−1)^j g_j ∏_(offwall marks on path)(1−2z).
So N−1 is an integer multilinear polynomial in the formal comparison bits, linear in g. This statement is valid on actual tapes with actual comparisons, including ties. Formal signs need not be independently realizable by anchored prime tapes.

## Exact precision support
For a monomial with h distinct comparison variables and one g_j, its coefficient is exactly 2(−2)^h(−1)^j times the number of paths visiting those named cells and ending at j. It is zero unless the cells occur on at least one common directed path. Between selected marks the path count is a binomial coefficient, and their product gives the exact multiplicity. Mod 2^a, terms with h≥a−1 disappear. Treat g_j parity bits as separate formal inputs (higher bits can only lower sign degree).

Let F(z)=Σ_(n≥0)2^popcount(n) z^n = ∏_(k≥0)(1+2z^(2^k)), and G(z)=F(z)−1−z/(1−z). The number of h-mark monomials whose coefficient has valuation exactly h+1 is
  [z^t] G(z)(F(z)−1)^h.
Proof: fix the descending depths of the h marks and bottom leaf. The root-to-first interval has positive length g and must travel a positive distance to an offwall mark; precisely 2^popcount(g)−1 possible positive displacements yield odd binomial coefficient (Lucas). When h=0 this is the direct interval to the nonzero-index leaf. Each of the h remaining intervals has positive length and 2^popcount(g) permissible displacements. Once offwall, the index never decreases. Distinct choices identify distinct ordered marks and leaf; multiplying the interval generating functions gives the count. When h=min(a−2,t−1) this is the exact top formal sign degree; nonzero examples take g=1 for the first interval, fill the later positive gaps, and choose a Lucas-allowed displacement. For a>t+1, the h=t−1 coefficient has every interval of length one, so all its path multiplicities are one. At a=1 the normalized apex is identically 1 mod2. All assertions here are about a formal binary compiler after E is supplied.

At dyadic depth t=2^k, the first sign-dependent layer (a=3, h=1) has exactly
  (4^(k+1)−1)/3 − 3^k
mixed sign×half-gap monomials. Indeed Σ_(j=1..t−1)2^pc(j)+pc(t−j) interpreted as the product 2^pc(j)·2^pc(t−j) equals (4^(k+1)−4)/3, by grouping v₂(j)=r: pc(j)+pc(t−j)=k+1−r and there are 2^(k−r−1) such j. Subtract Σ_(j=1..t−1)2^pc(j)=3^k−1.

The number of DISTINCT relative comparison bits that can occur at this precision is much smaller:
  Σ_(g=1..t−1)(2^pc(g)−1)=3^k−2^k.
For each such mark choose a terminal leaf reached by one Lucas-allowed displacement. Other marks cannot occur in a coefficient of valuation two. This distinguishes formal support cardinality from monomial count.

## Exact nonclassical cubic, and actual prime replays
Write each g_j in binary. A monomial of h sign bits and one gap digit at level l has coefficient divisible by 2^(1+h+l). Mod 1, the phase exponent (N−1)/2^a therefore has nonclassical degree at most a−1: a Boolean monomial of degree d divided by 2^b has finite-difference degree at most d+b−1. This bound follows by coordinate differences (a repeated difference multiplies its nonzero component by −2) and then expanding arbitrary translation differences into coordinate differences. Equality holds formally by restricting to all relative signs zero and the low bit of g_t; its coefficient is ±1/2^(a−1), with nonzero repeated difference of order a−1. Thus at a=4, after multiplying away the wall sign, the modulo-sixteen exponent is EXACTLY a nonclassical cubic on the independent formal bits, and has U4 norm one. No inference of pseudorandomness or inverse-theorem correlation for actual prime gaps follows: all actual signs are coupled deterministic functions of the initial row.

At a=3, use D as the ordinary left-minus-right difference, τ_(r,i)=D^r g_i mod2. Precisely
  N≡1+2D^t g_0−4 Σ_(1≤r≤t, i>0, i⊆(t−r)) z_(r,i) τ_(r,i)  (mod8).
In the last sum i⊆(t−r) denotes bit-submask. Since the first signs are supplied and the g row parity is known, the remaining observation is literally one XOR of the active relative comparisons (not all signs), plus the ordinary signed mod4 difference of g and the wall product E.

Replay: 45 path-subset coefficient enumerations through t=9 matched the generating function; 700 arbitrary nonnegative anchored tapes at t=2,4,...,128 checked the modulo8 formula. On genuine consecutive primes starting 2,3,... at t=2,4,...,1024, actual active mark counts were 0,3,9,28,102,317,1005,3098,9441,28829; at depth1024 the possible count is 58,025 rather than 524,800 total gates. All these finite apices were 1, and all predicted residues agreed. These are finite validations of the compiler, not a bound forcing the next prime wall value.

## Archive relations and proof burden
- [March OCF partial-bit machine](https://github.com/eliottcassidy2000/math/commit/16c66594011ca06e4b59d3c11b9d93b116f8b1a7): Hamilton-path enumeration assembles powers of two from odd-cycle independent sets. Here signed path submonomials assemble the normalized Gilbreath apex one dyadic bit at a time, with a Lucas support formula; no equivalence between the invariants.
- [March staircase Young diagram framework](https://github.com/eliottcassidy2000/math/commit/a68b3b5a78a80fc1338c0b4b030b82a4a967eecd): odd hook layer and recursive boundary stripping. Our first coordinate path can be stripped exactly as one multiplicative sign gauge; offwall comparisons then live in the remaining triangle and the first interval has one prohibited displacement.
- [December moving near-rim Rule90/150 trace](https://github.com/eliottcassidy2000/math/commit/3ceb68bf8435e2beb932f9b74f89ddf4bcee8d57): different rays identify different coefficient channels; here the two Lucas intervals around an offwall mark price when it can write a higher bit and explain why an ordinary parity trace alone omits the sign correction.
- The [archived admissible strict-chamber lift](https://github.com/eliottcassidy2000/math/commit/77cd674039774c22c6897db4043cf89304e83a02) shows arbitrary signs can be realized on unanchored admissible tapes with fixed residues, but does NOT establish that our relative bits are independently realizable on the anchored prime sequence. The original prime adjacency constraint remains essential.

Next test: use the exact active comparison bank to seek an arithmetic restriction on prime adjacency strong enough to force the signed integer apex, not merely its residue. The normalized phase being formally cubic mod16 is a structural identity, not a solution of Gilbreath or a new U4 inverse theorem.
