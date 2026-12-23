# Positive integer GRH square-knot observable with exact two-read transport (pass 160)

Directory 000099: operational technology excluded. Independent continuation of [integer RH quartic target](https://github.com/eliottcassidy2000/math/commit/71872bd3692ec2291e13b61bd0982f57434796b3) and Gauss's [all Dirichlet paired Smith chart](https://github.com/eliottcassidy2000/math/commit/c34a0d80526259a8a228fe54710a079f70c74d9b). We strip the paired reciprocal L-function law down to a discrete integer observer with no square roots or complex outputs, using standard character orthogonality. This is a GRH equivalence, not a proof.

Fix modulus q. For each unit residue a mod q define

    R_a(N)=sum_{n<=N,n=a mod q} mu(n)*(N²−n²),
    G_q(N)=sum_{a unit mod q} R_a(N)^2.

These are integer values and G>=0. Then GRH for all primitive Dirichlet characters of conductor dividing q is equivalent to

    G_q(N) = O_(epsilon,q)(N^(5+epsilon))

for every epsilon>0. The same statement at all q is full Dirichlet GRH. If only nonprincipal characters desired, replace phi(q)*G by phi(q)*G−(sum_a R_a)^2 (positive integer variance).

Proof. For each character chi modulo q, R_chi(N)=sum_a chi(a)R_a(N)=sum_{n<=N}mu(n)chi(n)(N²−n²). Character orthogonality gives sum_chi |R_chi|²=phi(q) G_q. Fix q, finite many, so G bound equivalent to every R_chi bound O(N^(5/2+epsilon)). For real X>=1 define S_chi(X)=sum_{n²<=X}mu(n)chi(n)*(X−n²). This is exactly linear on every interval between successive square knots, and S_chi(N²)=R_chi(N). Thus two adjacent square reads transfer any two-sided norm bound without approximation or derivative loss.

For Re s>1/2, Mellin cutoff yields integral_1^infty [S_chi(X)/X] X^(−s−1)dX=1/[s(s+1)L(2s,chi)]. Under GRH (or standard conditional Mertens bound), reciprocal L is O_epsilon(|Im s|^epsilon) uniformly in Re s>=1/4+delta for fixed q after removing finite imprimitive Euler factors; this follows from the same Littlewood log-L estimate as RH reciprocal bound. Shift contour to 1/4+delta, multiplier decays quadratically, hence S_chi(X)=O(X^(5/4+delta)). Conversely such bound gives Mellin holomorphy in Re s>1/4, so reciprocal L has no poles in Re(2s)>1/2; no numerator exists to cancel. Character functional equation and conjugation reflect left-side zeros to right-side zeros of a conjugate character. All chi modulo q cover primitive divisors; imprimitive Euler factors have no zeros in Re>0. Thus equivalence.

Exact difference transport:

    R_a(N+1)−R_a(N)=(2N+1) sum_{n<=N,n=a mod q} mu(n).

So the integer square knots carry the entire underlying Mertens residue word recursively, without approximation. Nevertheless a direct difference of big-O residual bounds does not itself recover the sharp Mertens exponent; analytic Mellin argument does.

## Four and eight named prime-ending registers
At q=10, units (1,3,9,7) in powers of3 form a cyclic order-four group. Let A,B,C,D be their R values. Exact orthogonal decomposition

    4G = (A+B+C+D)^2+(A−B+C−D)^2+2[(A−C)^2+(B−D)^2].

The last bracket is a literal two-leg quadratic norm for conjugate order-four characters, while the first two are principal and real quadratic sectors. This is a direct prime-ending class dictionary, not a claim about tournament orientation. At q=30, unit group is C4×C2; Walsh split along the second factor then apply same four-point decomposition to each side, accounting for all eight independent endings. Both give a positive integer sum-of-squares target.

## Three archive roots
- [Decimal mirror prime-gap wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/decimal-mirror-periodic-gap-wheel.md): keep residues 1,3,7,9 actual, not just parity.
- [CRT clock marginal and cycle budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-clock-marginal-cycle-fault-budgets.md): full joint transform protects the missing phase.
- [Collatz quarter-phase products](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-quarter-phase-fourteen-distinct-products-alternate-root.md): named signed sectors and exact square-knot transport.

Unlike positive Smith Mellin with numerator, this signed residue-square observer requires no cancellation rescue. Unlike the paired marked Smith model, it removes local auxiliary weights entirely, retaining only integer Möbius coefficients. The substantive challenge remains proving the exponent5 instead of trivial6; no GRH bound is established here.
