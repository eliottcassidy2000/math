# Joint Pollock gcd tails have a Stirling-number logarithmic correction

This combines [Lagrange's one-witness gcd law](https://github.com/eliottcassidy2000/math/commit/1bd192a1bb1cd7d8bdc41902555062f3d0fb092a), [Riemann's translated-pair residue rule](https://github.com/eliottcassidy2000/math/commit/93fd6bc8b6fa85d7574e06b83e497bc09a60ca50), and [Ramanujan's shift averaging](https://github.com/eliottcassidy2000/math/commit/c85a29a351d8697b5e33ac0838654882d0f1aeaf). The object here is the **common gcd of several independently shifted witnesses**, not their individual gcds and not a fixed-shift correlation law.

Use the unfiltered fixed positive-carry CRT chart. Write H=Y^(1/6), M=εH, with ε→0 and M→∞. Start with a uniform base witness in the chart; take r−1 independent uniform shifts along the direction E of the source, by kL with 1≤k≤S. Take M≪S≪sqrt(ε)H in the sense of ratios tending to infinity and zero, respectively. A fixed r≥1 is allowed. Let G_* be the gcd of the r individual witness gcds. If desired, require all r lifts to stay in the chart and the shifts (including the base shift 0) to be distinct. Put

```
s = r+2,   b = S(r,1)+S(r,2)+S(r,3),
```

where S(r,i) is a Stirling number of the second kind, zero for i>r. Then for a positive explicit constant A_r described below,

```
Pr(G_* > X) ~ A_r (log X)^(b−1) / [s (b−1)! X^s]     (1≪X=o(M)),
E[G_*^s] ~ A_r (log M)^b / b!.
```

For two witnesses the tail is of order X^(−4) log X, and the fourth moment grows as a constant times log² M. For three it is X^(−5) log⁴ X, and the fifth moment grows as log⁵ M. On the coprime (2,7) fixed-additive layer of [Cauchy's theorem](https://github.com/eliottcassidy2000/math/commit/c6bb1ffbe6a6de3de37151dfd5b7fa7829956825), primitivity instead holds identically; our growing-gap scaling is essential.

## Divisibility after averaging translations

At modulus n supported on the retained primes, the nonprimitive residue condition at level n is a base point on one of exactly R(n) marked positions indexed by cubic roots modulo n. Translation by kL E acts by an invertible translation of that root coordinate; each of the other r−1 marks can therefore be prescribed in exactly R(n) classes of k modulo n, given the base mark. For n=o(M) this gives uniformly
```
Pr(n | G_*) = (1+o(1)) R(n)^r / n^(r+3).
```
The base contributes the original four-dimensional congruence density, and each shift contributes one more coordinate. For all n the same expression is a uniform upper bound up to a constant depending on r and the chart. Indeed n≤CM necessarily since it divides the unchanged positive closing gap of the base; the old box bound applies to the base and the shift mesh bound holds since n≤CM≪S. For excluded primes R(n)=0. Prime-power counts, including 2,1,1,… at 3803, are the ones already determined by Lagrange.

For conditioning on distinct shifts, on any permitted residue-class tuple the collision fraction is O_r(n/S) by counting the remaining lifts of any one residue; this is negligible uniformly for n=o(M). For conditioning on chart membership, the shift leaves both short gaps unchanged and displaces the long coordinates in scaled units by O(S/H+S/(sqrt(ε)H)), uniformly. Use inner and outer Jordan approximations to the limiting cap, the same as in the original lattice Riemann sum. In those approximations the inner one stays inside the chart for every allowed shift, and the outer one contains every base point. Letting the boundary neighborhoods shrink proves the same divisibility asymptotic, with the total conditioning probability tending to one.

## The pole order is the orbit count

Set a=r+3 and Q_{p,e}=R_{p,e}^r, with Q_{p,0}=1. In the limiting exact gcd law, the probability at g is B(g)/g^a, with Dirichlet series for B having local factors
```
B_p(z) = sum_{e≥0} (Q_{p,e} − p^(−a) Q_{p,e+1}) z^e.
```
At unramified good primes the linear coefficient after factoring out the constant term is ρ_p^r+O_r(p^(−a)). This is the Frobenius fixed-point count on the r-fold Cartesian power of the three roots. Its S₃-orbits are indexed by the equality partition of the r positions into at most three blocks. With one block the stabilizer has order two, with two or three it is trivial. Thus the Dirichlet series factors as ζ_K(s') ζ_F(s')^(b−1) times a Dirichlet series absolutely convergent for Re(s')>1/2, where K is the cubic root field and F is its degree-six splitting field. This follows locally by multiplying by the corresponding reciprocal ideal Euler factors: constants converge as a positive product, linear terms match up to O_r(p^(−a)), and all higher coefficients have bounded growth in the exponent for fixed r. The finitely many exceptional Euler factors converge there too. Write A_r for the value of this correcting series at 1 times Res(ζ_K,1) Res(ζ_F,1)^(b−1). It is positive: all local factors are positive at 1.

The standard [ideal-counting estimate and convolution](https://pure.mpg.de/rest/items/item_3646496_3/component/file_3685369/content#page=2) give sum_(g≤x) B(g) ~ A_r x(log x)^(b−1)/(b−1)!. In detail, convolving b field ideal counts yields the product of residues times x(log x)^(b−1)/(b−1)! by induction and partial summation against the weighted harmonic sum of the next ideal coefficients. For a direct induction, use the power-saving ideal-counting error for the factor summed on x/n: the sum of its errors against the other b−1 coefficients is O(x(log(2x))^(b−2)), by the previous summatory bound. The weighted sum of the b−1 coefficients has leading power (log x)^(b−1)/(b−1)! by partial summation. The absolutely convergent correction preserves the leading term by dominated convergence. Applying the same factorization to R(g)^r (remove the −p^(−a) terms) gives the upper bound sum_(g≤x) R(g)^r ≪ x(log(2x))^(b−1).

## Uniform transport and the moment

Partial summation of the limiting law gives the displayed tail. The finite-chart transport is the same two-variable truncation as in the one-point proof: expand the exact gcd events by Möbius inversion over g>X and k≥1. The terms with g>TX or k>T are uniformly negligible as T→∞ relative to X^(−s)(log X)^(b−1), by the summatory bound, submultiplicativity of R and a>1. In the retained region gk≤T²X=o(M), use the uniform divisor estimate. It also gives the global upper bound O(X^(−s)(log(2X))^(b−1)) for X≥1. Integrate the tail against s X^(s−1) between log M and M/log M to obtain A_r(log M)^b/b!. Both omitted end ranges have lower order by that upper bound and G_*≤CM. This yields a tail for actual chart lifts in the specified regime, not just a claim about a limiting Euler product.
