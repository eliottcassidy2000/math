# Full erased-gcd growth and the shape of its prime support

Continue with Q=2^h, M=LQ for fixed dyadic L>=2, and G the gcd of the proper binomial coefficients at multiples of Q. Put v_a=(L^-1 mod a) in the least positive convention for each positive odd a. The full integer, with no primes omitted, satisfies
\[
\log G = A_L Q+o(Q),\qquad A_L=\sum_{a\ {\rm odd}}\frac1{a v_a}.
\]
Moreover
\[
\frac1Q\sum_{p\mid G} v_p(G)\log p\,\delta_{p/M}
\quad\Longrightarrow\quad
L\,\mathbf1_{\bigcup_{a\ {\rm odd}} I_a}(x)\,dx,
\qquad
I_a=\left(\frac1a-\frac1{L a v_a},\,\frac1a\right).
\]
All intervals are disjoint (apart from possible touching endpoints), as was already implicit in the exact integer compiler. An unweighted uniform choice among distinct prime factors has the same weak limit after normalizing the right side to total mass one.

Proof. For p>sqrt(M) the exponent is one. On any fixed finite bank of a, the interval formula and the prime number theorem with Chebyshev weights give the displayed density on I_a. The tails in a are uniformly negligible: the prime-count proof bounds their size by O_L(Q/(D log Q))+o(Q/log Q) for a>D, and each prime has weight at most log M. The primes p<=sqrt(M) contribute at most sqrt(M) log M=o(Q), because a base-p subtraction has at most floor(log_p M) borrow transitions. The unweighted contribution of the latter primes is also o(Q/log Q). This proves the two measure limits. The log of G is the total prime weight.

## Closed form of the constant

For each odd residue r in [1,L-1] let k_r be the odd least positive residue solving k_r r=-1 modulo L. Then for a=r mod L one has Lv_a=1+k_r a, including a=1. Partial fractions along the residue class give the finite formula
\[
A_L=\sum_{\substack{1\le r<L\\r\ {\rm odd}}}
\left[\psi\!\left(\frac{r+1/k_r}{L}\right)-\psi\!\left(\frac rL\right)\right],
\]
where the digamma difference can equivalently be defined by the convergent series sum_{n>=0}(1/(n+x)-1/(n+y)) for psi(y)-psi(x).

At L=2 this gives 2 log 2, the usual central binomial coefficient constant. At L=4 it gives
\[
A_4=\psi(1/3)-\psi(1/4)+\psi(1)-\psi(3/4)
    =6\log 2-\tfrac32\log3-\frac{\pi}{2\sqrt3}.
\]
The last equality uses the digamma reflection and multiplication identities: the reflected quarter pair sums to -2 gamma-6 log 2, and the third is -gamma-(3/2)log 3-pi/(2 sqrt 3). Thus the gcd of the quarter and half binomial reads in row 4Q is exponentially large with this exact rate, and the normalized prime distribution has an explicit disjoint-interval density rather than an approximate independence heuristic.
