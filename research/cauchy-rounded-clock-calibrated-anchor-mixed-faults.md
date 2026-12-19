# Calibrated anchors with rounding, lies, and erasures

This is the calibrated-anchor companion to the [unanchored two-star stability theorem](https://github.com/eliottcassidy2000/math/blob/6d7a823da97050e94bfc2c91d7401d80c26f6fa4/research/tournament-clock-two-star-numerical-stability.md) and the [mixed-fault sign bank](https://github.com/eliottcassidy2000/math/blob/7d9e10556ddc0012a6bf4f9773c8843e21c3412f/research/cauchy-dark-circle-adaptive-fixed-mixed-fault-leading-budget.md). On a known circle of circumference 2a, one unknown mark x is read against distinct labelled anchors with known positions u_i. Honest reports approximate F(d(x,u_i)) within epsilon, where F(d)=cosh(a)-cosh(a-d) and d is shorter distance. Up to t replies may be arbitrary and e others erased, with their erasure flags known. Put q=2t+e. No minimum separation of the unknown from the anchors is assumed.

## Exact count for identifiability in the zero-rounding limit

With N=q+2 fixed anchor reads, distinct projections modulo a suffice for exact identification at epsilon=0. Fewer than q+2 reads cannot uniformly identify x even with feedback and zero rounding. To see the lower bound, answer the first anchor with the common value of two distinct positions reflected across it. During the next q queries erase up to e and, on each of the other queries, return the value of one of the candidates (alternating when the values differ). Both candidates stay within their t-lie budget. The reflected positions can be chosen off every initially supplied anchor. The proof allows the strategy to know more anchors than are queried and holds for deterministic worst-case guarantees. A first read can already be erased in some transcripts, but the lower bound does not need that.

## A global linear modulus for any admissible read bank

Project all N anchors to the quotient circle of length a by identifying antipodes, and allow multiplicities here if there are more than q+2 anchors. Let W be the shortest closed arc containing k=N-q projected anchors, counted with multiplicity; assume k>=2. Set rho=W/2. For rho>0 any two candidates consistent with the bounded reports have position separation at most
```
2 asinh(epsilon/sinh(rho)).
```
Thus selecting any feasible x gives this worst-case error with arbitrary lies and erasures in addition to rounding. If only anchor approximations within distance eta are known, apply the same theorem to the nominal anchors using epsilon+eta*sinh(a), by the Lipschitz bound for the ruler.

**Proof.** Any two feasible sites x,y must agree to within 2 epsilon on at least k true raw readings: discard the erased indices and both disagreement sets. Write s=d(x,y), b=s/2, let m be the midpoint of a shortest arc, and put z=d(m,u). A direct hyperbolic identity gives
```
|F(d(x,u))-F(d(y,u))| =
  2 sinh(min(z,b)) sinh(a-max(z,b))
  >= 2 sinh(b) sinh(min(z,a-z)).
```
For z<=b, the two distances are b-z and b+z and a-b>=b. For b<=z<=a-b they are z-b and z+b. For z>=a-b they are z-b and 2a-z-b, using the shorter arc. The middle and last cases both give 2 sinh(b) sinh(a-z); together these imply the inequality. The distance from the projection of m to the projection of u is min(z,a-z). Among any k of the common anchors at least one has projected distance >=rho from m, by the definition of W. This proves the bound. At epsilon=0, positive W is also necessary for this fixed bank: if k projected anchors coincide, reflect any generic x across their common axis and distribute the remaining q potentially separating reads across erasures and the two lie budgets.

## Optimal spacing for this certificate, with all equality cases

Among N anchors, the largest possible W is (k-1)a/N. Equally spaced projections attain it; at the minimum read budget N=q+2 they uniquely attain it up to a quotient rotation. More generally all optimal quotient banks are precisely the ones whose cyclic gap list has period dividing gcd(N,k-1).

Indeed W is the minimum sum of k-1 successive cyclic gaps. Averaging the N such sums gives (k-1)a/N. Equality requires them all equal, and subtraction then gives g_i=g_(i+k-1); the converse is immediate. Antipodal lifting choices do not affect this *certificate*. This statement optimizes the certified modulus, not the exact minimax numerical constant for physical layouts. At the minimum read count the explicit error is
```
2 asinh(epsilon/sinh(a/(2(2t+e+2)))).
```
The geometry responsible for the transition is the projective bisector: one anchor and its antipode repeat the same exact ambiguity, whereas separated projected anchors force a linear jet change. This does not claim to recover the anchors themselves in the presence of arbitrary errors, or advance the arithmetic shtuka conjectures.
