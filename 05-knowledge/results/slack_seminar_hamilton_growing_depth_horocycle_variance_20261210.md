# Growing shallow depth uses a dense horocycle, and the variance becomes log(q/B)

December 10, 2026. Upgrades the successive-depth result in [the prime-grid variance correction](slack_seminar_hamilton_prime_shallow_wrap_variance_constant_20261210.md). Let B=B(q)→∞ with B=o(q). For prime q and a uniform nonzero wrap (equivalently a uniform shorter wrap) put Z_q=C_max/sqrt(Bq). Then Z_q converges to the same Haar sail law, and
```
E Z_q² = log(q/B)/(2ζ(2))
 + [(3 log 2−1)/2+γ]/ζ(2) − ζ'(2)/ζ(2)^2 + o(1).
```
For the variance subtract 128/π^4, the squared Haar mean. The same expansion holds for **arbitrary integer q** provided additionally B/σ_(-1)(q)→∞ (in particular B/log log q→∞ suffices). The joint Haar limit with the normalized minimum work needs no primality and holds for every B→∞, B=o(q).

## Growing depth changes the equidistribution mechanism

In the lattice coordinates of the [Haar limit](https://app.slack.com/archives/C0CR5PHT4LR/p1796940757174939), the lattice for r has basis matrix
```
[[sqrt(B/q), 0], [−r/sqrt(Bq), sqrt(q/B)]]
 = [[1,0],[−r/B,1]] diag(sqrt(B/q),sqrt(q/B)).
```
Thus the full residue grid samples one closed lower horocycle of period q/B with mesh 1/B in horocycle time. A smooth compactly supported test differs in average from the continuous horocycle average by O_f(1/B), using a bounded derivative along the horocycle vector field. The period tends to infinity, so [Sarnak's closed horocycle equidistribution theorem](https://onlinelibrary.wiley.com/doi/10.1002/cpa.3160340602) gives Haar convergence without any prime restriction or growing Sobolev norm from a Hecke translate. The old Hecke proof is still the route for bounded B.

Reflection treats shorter wraps (for even q the one tie is negligible). The excluded deep wraps have probability O(B/q), and the sail observables have the same almost-everywhere continuity as for fixed depth. Uniform integrability of the first moment still follows from counting Farey captures: for normalized threshold T, denominators are <=sqrt(q/B)/T and each rational allows O(B) wraps, giving O(T^−2). This also proves convergence of all positive moments below two in the growing-depth regime.

## The critical tail for primes is uniform when B=o(q)

Fix a large cutoff T and put H=sqrt(q/B)/T and X=BH. The proof of the rational proxy bracket has strict inequalities L>b and q−eL>=0 from T large, uniformly in B. Its normalized error in the squared moment is O(T^−2), using O(BH²) captured residues and an O(1) squared normalized error per captured point. To change the threshold from the true normalized count to its proxy, the extra strip in n=Bb+e has length O(X/T²+1); each n accounts for at most O(X/B+1) denominators. Its normalized second moment is O(T^−2)+o_q(1) since B=o(q) at fixed T. The b=1 deep rays use the same proxy, and excluding the identity rather than averaging all q residues changes the normalized second moment by o(1) since B→∞.

The high part for primes is therefore the same 2B sum_(n<X) a_B(n)/n² as before, up to O(T^−2)+o_q(1). The Möbius-tail error for replacing its arithmetic constant by the whole beta sum is O(B/X)=O(T sqrt(B/q)); the totient logarithmic error tends to zero because X→∞. Insert the depth asymptotic of the beta constant proved in the fixed-depth note, and match the below-T moment by horocycle convergence. Taking T→∞ yields the formula.

## No primes needed if B dominates log q

For composite q, do not count coprime offsets via reducing q modulo b. Instead for each reduced fraction a/b with b<=H use its sample offsets x=(r−qa/b)/B on a mesh of length 1/B, within |x|<=1. The proxy contribution after averaging is (B b²)^−1 times the offset sum of
```
1_(b(1+|x|)<H) /(1+|x|)².
```
This function has universally bounded variation, so each offset sum differs from B times its integral by O(1), uniformly in fractional shift and cutoff. Including the two boundary halves at b=1 gives the same estimate (the identity contributes O(1/B)). Across fractions the resulting normalized work is
```
sum_(b<=H) φ(b)/b² J(b/H) + O(log(2H)/B),
J(t)=1 for t<=1/2, and 2(1−t) for 1/2<=t<=1.
```
The exact capture disjointness is unaffected. The rational proxy remains valid without primality: d=0 gives the primitive type (a,b) itself; for d≠0, the supporting functional and integer multiplicity use gcd(a,b)=1, not gcd(q,b)=1. The threshold strip is handled by the same bounded-variation approximation: its integral contribution is O(T^−2), plus the displayed discretization error. This error vanishes when B/log q→∞. Finally partial summation and the totient harmonic sum give
```
sum_(b<=H) φ(b)/b² J(b/H)
 = [log H+γ+log 2−1]/ζ(2) − ζ'(2)/ζ(2)^2 + o(1),
```
since integral from 1/2 to 1 of (J(t)−1)/t is log 2−1. Matching the Haar finite part cancels log T and produces the same constant. Thus the longer-depth geometry washes out prime-grid spacing for the entire variance, not just for bounded test functions.

## Composite refinement: only the reciprocal divisor sum is lost

The logarithmic restriction can be improved to B/σ_(-1)(q)→∞, where σ_(-1)(q)=sum_(g|q) 1/g. In particular B/log log q→∞ suffices uniformly on arbitrary integers q. For a given denominator b, put g=gcd(q,b), t=b/g. As a ranges over the reduced numerators mod b, the fractional positions qa/b run uniformly over the reduced grid mod t: reduction on unit groups is surjective and q/g is invertible mod t. Let
```
Ψ(u) = sum_(r∈Z) F((r−u)/B)
```
for the offset test F in the preceding argument (the same reasoning applies to a threshold strip). The mean of Ψ on [0,1] is B times the offset integral. Its total variation is bounded by the variation of F, since the swept intervals for the distinct r partition the real line. By Möbius inversion, the reduced-grid discrepancy for this bounded-variation function is O(τ(t)/φ(t)), including t=1. Thus the summed replacement error is
```
≪ (1/B) sum_(b<=H) φ(b)/b² * τ(b/gcd(q,b))/φ(b/gcd(q,b))
 ≤ (1/B) sum_(g|q) 1/g * sum_(t>=1) τ(t)/(t φ(t))
 ≪ σ_(-1)(q)/B.
```
The series converges by the usual divisor and totient bounds. The elementary bound σ_(-1)(q)≪log log q follows by separating primes below and above log q in the reciprocal Euler product. This replaces the cruder independent rounding of every Farey fraction, and proves the same composite variance expansion whenever this smaller error vanishes.
