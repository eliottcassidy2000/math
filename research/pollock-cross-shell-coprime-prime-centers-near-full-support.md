# Cross-shell overlap of the five-tetrahedron reflection charts

[Euler's collision estimate](https://github.com/eliottcassidy2000/math/blob/0118a8c695ddcb0082f89acec912f1d668f69174/research/euler-pollock-pair-center-gcd-collision-budget.md) concerns one fixed pair of centers and singleton. The next issue is whether two different shells could represent almost the same heights. The following bounds overlaps even when a center is changed, provided a single prime center is kept and the other centers are distinct comparable primes.

Put F(x)=(x³−x)/6. A shell with common center a, second center b and singleton c is
```
S(a;b,c) = { 2F(a)+2F(b)+F(c) + a x² + b y² },
```
where a,b are distinct primes of size comparable to H, c is positive of size O(H), and the nonnegative x,y are in intervals of length at most O(H) such that all four paired indices stay at least 2. Each shell has five positive tetrahedral summands (counting multiplicity).

**Theorem.** For distinct labels (b,c) and (b',c') with a fixed, the number of ordered offset-pair collisions is O_ε(H^(1+ε)), uniformly over all such primes and singletons. For the same shell the corresponding off-diagonal bound holds as well. In particular if each box contains Ω(H²) offset pairs and K different shells are used, the union of their heights has at least
```
    ≫_ε (K H²)/(1 + K H^(−1+ε))
```
members. Hence at least H different shells suffice for Ω_ε(H^(3−ε)) distinct heights. One can place the construction inside every fixed relative interval [X,(1+δ)X] for sufficiently large X and any fixed δ>0. This is a near-full support exponent, not an exact cover or a natural density one claim for these paired charts.

## One shared prime controls all ordinary collisions

A collision takes the form
```
a(x²−x'²)+b y²−b' y'² = L,
```
with L the difference of the shell baselines, of magnitude O(H³). Modulo the common prime a, the pair (y,y') lies on a conic. Since b' is nonzero mod a, for each y there are at most two y' residues; as the boxes are of length O(a), this gives O(H) actual pairs. For each such pair for which x²−x'² is nonzero, the difference factors as (x−x')(x+x'), giving O_ε(H^ε) choices. This uses the same *named* a even when the other center changes.

## The zero-difference branch needs a different certificate

If x=x', the remaining condition is b y²−b' y'²=L. If b=b', different singletons give L≠0 and divisor factorization bounds (y,y'). If b≠b' and L=0, distinct primes make b/b' nonsquare, so y=y'=0.

In the remaining case multiply by b and write Z=b y+y'√(bb'). The norm of Z in the real *quadratic* field is bL≠0. There are at most τ(|bL|)² ideals of this norm: at each rational prime each of the at most two prime ideals has exponent bounded by the given norm exponent. For any one principal ideal, its generators are a coset of the unit group. Both real embeddings of the allowed Z have absolute value O(H²), and their nonzero integral norm means either absolute value is also ≫H^(−2). Powers of a fundamental unit therefore contribute O(log H) candidates, uniformly in the field (a real quadratic unit with absolute value >1 is at least the golden ratio). This bounds the solutions by H^ε after slightly adjusting ε. Multiplying by the O(H) choices of x closes the zero branch. For a single shell the only missed case is b=b',L=0,x=x', which forces y=y' and is the diagonal, not a collision.

Sum the representation multiplicities from all K boxes and apply Cauchy–Schwarz. Their first moment is Ω(KH²); their second is O(KH²+K²H^(1+ε)). This proves the union bound. It also proves: at K≤H^(1−δ), a proportion 1−O(H^(−δ/2)) of all offset records have no collision with any record in the bank, using the bound with ε=δ/2.

To place the union in a prescribed relative interval, choose H≈X^(1/3) and choose a small fixed relative interval of centers and singletons near (6(1+δ/2)X/5)^(1/3). Their baselines are then strictly inside [X,(1+δ)X]. Choose the offsets in [0,ηH] with a sufficiently small fixed η so the quadratic corrections stay inside that window. The prime number theorem gives two distinct primes there; keeping both fixed and taking all Ω(H) singletons already proves the claimed union bound. The variable-prime version allows choosing many more shells without invalidating the collision estimate.

The two branches of the proof are structurally different; the quadratic-field argument is used only when the first factorization reads zero. This continues the [positive local Petersen slice](./pollock-petersen-five-sum-balanced-all-moduli.md), the [exact split-center norm test](./pollock-octahedral-split-center-exact-norm-and-radius-budget.md), and the [three-slot fixed-moment ladder](./littlewood-pollock-growing-angular-three-slot-ladder.md), without assuming any of these sparse constructions already hits all exact heights.
