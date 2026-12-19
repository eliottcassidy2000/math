# A polynomial group-order encoding cannot intertwine Collatz and Aut

**Theorem.** Let P be a nonconstant rational polynomial taking positive integer values at every sufficiently large positive integer. For either ordinary Collatz C (odd branch 3n+1) or its shortcut (odd branch (3n+1)/2), there is no family of finite groups G_n satisfying |G_n|=P(n) and Aut(G_n)≅G_{C(n)} for all sufficiently large n. In one branch there are infinitely many prime-divisibility obstructions. In particular no fixed scaling or affine change of group order works.

## Group-order obstruction

For any finite G and prime p, **p² divides |G| ⇒ p divides |Aut(G)|**. Otherwise p cannot divide |Inn(G)|=|G/Z(G)|, so the Sylow p-subgroup A is central. It splits as a direct factor. For a self-contained splitting argument, write the central extension by Q=G/A using an additive cocycle c(x,y) in A, and sum its identity over the last variable z. With S(x)=Σ_z c(x,z) this gives |Q|c(x,y)=S(x)+S(y)−S(xy). Multiplication by |Q| is invertible on A; thus c is a coboundary. Now A has an order-p automorphism: multiplication by 1+p^(e−1) on a cyclic factor of order p^e≥p², or a transvection if A is elementary abelian of rank at least two. Extend by the identity.

Also if |G| and |Aut(G)| are coprime then G is abelian because Inn(G) is trivial, and of squarefree order by the same obstruction, hence cyclic. Such an edge cannot increase order. In particular every literal odd Collatz order step is impossible: its endpoints are coprime and increasing.

## A forbidden prime on an arithmetic branch

Write n=2t+b, b∈{0,1}; set A_b(t)=P(2t+b), B_b(t)=P(C(2t+b)). On at least one branch there is an irreducible H dividing A_b but not B_b. Otherwise both affine formulas would map the finite nonempty complex root set of P into itself. Invariance under repeatedly halving forces the root set to be {0}, but the odd affine formula does not fix zero. This evaluates polynomials on complex roots, not the Collatz map on zero.

Choose H primitive integral. Apart from finitely many primes dividing denominators, a leading coefficient, the discriminant, or a cleared resultant of H and B_b, a root of H mod p is simple and is not a root of B_b. Infinitely many primes admit such a root: a nonconstant integer polynomial H has infinitely many prime divisors among its nonzero values. For the latter elementary fact, translate to H(0)≠0; if there were only a finite set S of prime divisors, take t a multiple of H(0)∏_(p in S)p. The integer H(t)/H(0) is then 1 mod every p∈S and can have arbitrarily large absolute value, a contradiction.

Lift a root t mod p to t mod p² by the linear congruence H(t+kp)≡H(t)+kpH'(t) mod p². This forces p²|A_b(t) but p∤B_b(t); arbitrarily large t satisfy the congruence. That contradicts the group-order obstruction. The proof also applies to rational-function orders defined and integral eventually: such a function must be a polynomial, since polynomial division leaves a remainder tending to zero, while the polynomial part has a fixed denominator bound on integral inputs.

## What survives the obstruction

This does not rule out a correspondence through marks not determined by group order. The [marked dihedral example](https://github.com/eliottcassidy2000/math/blob/8770564cf4ce089a65a702bc259e10c9d13ea945/research/automorphism-towers-marked-dihedral-wedge-limits.md) illustrates why: the abstract group repeats while the conjugation map doubles an address. Ordinary finite abstract loops of length >1 are the distinct question in [Thomas §5.2](https://sites.math.rutgers.edu/~sthomas/tower.pdf#page=108).

Ruling out additional Collatz cycles alone would not establish convergence: a non-entering orbit could be unbounded. An equivalence to the existence of a nontrivial finite tower loop would also need to handle that failure mode. The [linked Hajiaghayi–Yun paper](https://arxiv.org/abs/2612.22610) treats Group and Directed Steiner Tree approximation; it is not used as a theorem about either dynamics.
