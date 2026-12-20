# Modulus-uniform unit-cylinder counts sharpen the optimal digit recoding error

[Euler's prefix-budget theorem](https://github.com/eliottcassidy2000/math/blob/52fe6031da933800da3a8c07b9957b539ae42107/research/euler-erdos-omission-optimal-unit-digit-read-budget.md) minimizes unresolved cylinders at every depth. In the [same-prime recoding](https://github.com/eliottcassidy2000/math/blob/7cf703af84008de2b30b12920eb2f197e2744ce7/research/erdos-omission-exact-deterministic-unit-digit-recoding.md) the previous raw per-cylinder error contained its modulus. For a *specified unit class*, one can remove that factor by applying the divisor hyperbola directly to the class, without taking absolute values of character sums one by one.

Fix finitely many marked primes and any valuation subsets there, and prescribe unit residues of any selection of those primes to arbitrary finite depths. Let Q be the product of the prime-power moduli of the unit prescriptions. In either incidence lane the joint raw count is
```
 count(C, unit cylinders) = count(C)/phi(Q) + O(sqrt(X) log(2X)),
```
with a constant depending only on the fixed prime set, **not** on the cylinder depths or labels. In particular this is uniform even when the modulus grows with X.

Proof. First strip the named prime powers from n, retaining their valuation choices, and call the remaining integer m. The unit prescriptions for m combine into a single unit class mod Q by CRT: each unit part differs from m by a known unit multiplier from the other stripped powers. Let P be the product of all the marked primes, so (m,P)=1. For the divisor weight tau(m), use the hyperbola split m=x y with x,y coprime to P. For each fixed x in a short half, the allowed y are one residue class mod Q, with the coprimality to primes of P outside Q imposed by a fixed inclusion-exclusion. The count up to any bound T equals a main term independent of the unit residue, with error O(2^omega(P)): each allowed class with a fixed extra divisibility has uniform modulus Q times that divisor and output floor error at most one. The square overlap in the hyperbola has the same bound per x. Therefore the tau count in any one unit class differs from its average over all unit classes by O_P(sqrt(Y)), uniformly in Q. Apply 2^omega=mu-on-squares convolved with tau; the square divisors are coprime to P and act by invertible residue multiplication, and summing the square-root errors gives O_P(sqrt(Y) log(2Y)). Finally sum the stripped valuation weights with square-root scaling; the product of finitely many convergent geometric sums bounds the error. The finite bookkeeping atoms and the negative lane's dilation by two are handled as in the earlier unit-digit law.

## Consequences for digit budgets

For one prime and a finite k-label optimal prefix rule, each depth settles at most p(k-1) new cylinders and leaves at most k-1 unresolved. Take depth d so that phi(p^d) is comparable to sqrt X. Summing O(d) uniform cylinder discrepancies and counting the unresolved cylinders exactly as such gives
```
 normalized error O(X^(-1/2) log X)
```
for the entire deterministic recoding, through both leading cutoff terms. There is no need to balance a growing modulus penalty against cell mass. In particular the same depth-optimal rule keeps its optimal unresolved probabilities in the reference uniform digit model.

For r fixed same-prime recoders used at distinct primes, each fixed output tuple is a disjoint union of O((log X)^r) products of settled cylinders, plus a subset of the union of unresolved events. The joint uniform estimate applies to every product cylinder. Thus the error becomes O(X^-1/2 (log X)^r) for simultaneous recoding, with limiting channel probabilities multiplying in each fixed valuation fiber. This pertains to incidence counts for the restricted rectangular omission host, not exact finite arithmetic equality or a cryptographic source.
