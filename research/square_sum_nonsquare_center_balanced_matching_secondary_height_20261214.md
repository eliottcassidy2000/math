# Almost-linear balanced conflict matchings at nonsquare fixed centers

Fix C>0 with 2C nonsquare. For every ε>0 and sufficiently large r the minimum height at center C satisfies
```
H_C(r) ≥ r² + c(C,ε) r² / (log r)^(log 4 − 1 + ε).
```
This proves a substantial secondary lower term without deciding whether the leading constant is 1. The argument strengthens the [quadratic null-direction construction](https://github.com/eliottcassidy2000/math/blob/418e139b8907fc757116f31a416e785288ce525c/research/square_sum_port_conflicts_linear_rigidity_quadratic_families_20261214.md#a-secondary-lower-term-for-every-fixed-center), which supplied a matching of order √M. It uses neither a positive-density affine family nor the conjectured balanced-divisor upper bound in the [port-only reduction](https://github.com/eliottcassidy2000/math/blob/5884ecc31d170227e4c6c282c266d3cda559ac31/research/square_sum_fixed_centers_parity_switch_and_port_reduction_20261214.md).

## First keep distinct conflict edges, not just hit roots

Set F(b)=b²−2C. For each odd squarefree d∈[M/16,M/15] coprime to 2C, and each root u mod d of F, take 0≤u<d. Exactly one of b=u+3d or b=u+4d is odd. Let e=F(b)/d, then e is odd and
```
a=(e−d)/2,    z=(e+d)/2,
a²+b²−z²=2C.
```
For sufficiently large M depending on C, both a,b are bounded below by a positive constant times M, and b<a<M: b/d∈[3,5), so a/d=((b/d)²−1)/2−C/d², which strictly exceeds b/d on this range and is <12. The unordered pair of roots determines b as its smaller member, then determines d=z−a and u=b mod d. Thus every such (d,u) gives a **different** genuine edge of the port graph.

The number of these pairs is asymptotic to a positive constant times M. Here is an elementary proof of the modulus average. Let χ be the nonprincipal real quadratic character of 2C, and let ρ(d) count roots of F modulo d. For the squarefree moduli coprime to 2C, the Dirichlet series of ρ is
```
∏_(p∤2C) (1+(1+χ(p))p^(−s)) = ζ(s)L(s,χ) A(s).
```
The local factors of A at good primes, in x=p^(−s), are 1−3x²+2x³ for χ(p)=1 and 1−x² otherwise. Bad primes contribute only finitely many polynomial factors and A(1)>0. The Dirichlet series of A is absolutely convergent for Re(s)>1/2. By the Dirichlet hyperbola identity and bounded partial sums of the fixed nonprincipal character, the summatory function of 1*χ is L(1,χ)X+O_C(√X). Convolution with A’s coefficients gives A(1)L(1,χ)X+O_C(X^(3/4)); use absolute convergence at 3/4 for both convolution errors. Subtracting at M/15 and M/16 yields ≫_C M edges. This step counts edges; treating these as disjoint would be unjustified.

## Bound port degrees by localized divisors

Use only the edge graph just constructed. For a vertex t in this graph the other root w and its square z determine a positive divisor d′=z−w of F(t), and d′ in turn determines w. Since both roots are bounded below by constant multiples of M and above by M, all these d′ lie in one fixed-ratio interval [c₀M,M]. Thus the vertex degree is O(Δ(F(t))), where Δ(n) is Hooley’s maximal number of divisors in one interval (D,eD]. The polynomial F is irreducible and has no fixed prime divisor (F(1)−F(0)=1). By [Nair–Tenenbaum, Short sums of certain arithmetic functions, equation (3)](https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf#page=2), for every fixed real v>1 the moment bound over roots in an interval comparable to M is
```
Σ Δ(F(t))^v ≪_(C,v) M (log M)^(2^v−v−1+o(1)).
```
Use finitely many dyadic intervals to cover the physical root range in question. The exponential factor involving the third iterated logarithm in their result is (log M)^o(1).

Take any maximal matching of size m in the constructed graph. Its 2m endpoints meet every edge. By Hölder their total degree is at most
```
(2m)^(1−1/v) · (Σ_t deg(t)^v)^(1/v).
```
With ≫_C M edges this gives m ≫_(C,v) M/(log M)^((2^v−v−1)/(v−1)+o(1)). The exponent tends to 2 log 2−1 as v decreases to 1. Choosing v>1 sufficiently close to 1 for a requested ε gives a matching of size ≫_(C,ε) M/(log M)^(log 4−1+ε). This handles arbitrarily concentrated edge multiplicities without replacing the balanced-divisor degree by the much larger full divisor count.

Every independent port bank loses at least one root per matched edge, so r ≤ M−c M/(log M)^(log 4−1+ε) when it has r arms through root cutoff M. For height H the cutoff is floor(√(H+C)); inverting the inequality proves the stated lower bound, with the fixed center shift absorbed. The constants are for fixed C only, not for a center that can vary with r.

The result confines the remaining problem on both sides: a balanced-divisor *upper bound on incident roots* would allow the leading coefficient 1, while the edge matching above shows the secondary error then cannot be smaller than this inverse-logarithmic term.
