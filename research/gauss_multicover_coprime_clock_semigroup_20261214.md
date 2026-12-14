# Exact cover semigroup for independent cyclotomic clocks

[The cyclotomic modulus](https://github.com/eliottcassidy2000/math/commit/d617b48baa993f8b45193dbe522bb772754d4013) gives the eventually admissible multiples. When the roots split across coprime clocks, the *entire* nonnegative exact-cover semigroup can be computed by a smaller collection of clocks. In particular, when all cyclotomic orders of the motif B are prime powers, the semigroup is
```
⟨ h/p^{e_p} : e_p>0 ⟩,   h=B(1),   e_p=#{j≥1: Φ_(p^j) | B}.
```
Use hℕ if there are no nontrivial cyclotomic orders. Repeated factors still count once.

## Positive splitting under coprime clocks

Suppose all cyclotomic orders of B divide some member of a pairwise coprime clock list L_1,…,L_s (one can omit 1). Take all admissible words of period dividing L=∏ L_i, which includes every exact cover by the Fourier criterion. By CRT, write its address as (u_1,…,u_s). Every Fourier character with nonzero coefficient is constant or depends on just one u_i; mixed characters have order divisible by nontrivial factors of at least two clock groups. Thus the word is a sum of one-coordinate functions. More concretely, the anchored functions
```
c_i(u)=a(0,…,u,…,0)−a(0,…,0)
```
are integer, and a=a(0)+Σ c_i. Write b_i=c_i−min c_i and c=a(0)+Σmin c_i. The minima can be realized simultaneously, so c=min a≥0, and all b_i≥0. Each b_i has only frequencies allowed by B, because anchoring and minimizing change only the constant in that coordinate. Consequently each is an exact cover on its own clock, of multiplicity h times its mean; c is a constant cover. The reverse construction is simply addition. Hence the full semigroup is the sum of the separate clock semigroups. This is a positive decomposition, not merely a Fourier decomposition over the rationals.

## Prime-power clocks: no small holes within a single clock

For L_i=p^a, define D_i using just cyclotomic factors with order dividing L_i. Then
```
J_i=(1+⋯+z^(p^a−1))/D_i
   = ∏_{1≤j≤a, Φ_(p^j)∤B} (1+z^(p^(j−1))+⋯+z^((p−1)p^(j−1))).
```
The polynomial J_i has nonnegative integer coefficients, so the single-clock modulus h/p^{e_p} is attained by the construction. All attainable values on that clock are multiples of it by monic reduction. Adding the clocks proves the stated semigroup formula.

If there are two active primes with a=p^{e_p}, b=q^{e_q}, put g=h/(ab). The exact multiplicities are g⟨a,b⟩. The largest missing *positive multiple of g*, if any, is g(ab−a−b), and the first place after which all multiples of g occur is g(a−1)(b−1). The standard two-generator calculation follows by taking, modulo a, the unique least representative jb with 0≤j<a; the greatest hole in that class is jb−a. In particular the Pascal motif (1+z+z²)(1+z⁴) has clock groups 3 and 8, generators 2 and 3, and the only missing positive multiplicity is 1. This explains the previously computed exception without solving its integer program.

## Why mixed modes are the right next distinction

A root of order involving two clock primes permits a term supported on more than one coordinate, and then the coordinate minima need not be attainable together. The proof still applies when a mixed cluster is kept as a single clock coprime to all the others. Thus the graph connecting primes that appear together in a cyclotomic order gives a canonical first decomposition of the nonnegative problem; only connected clusters need their own finite integer solve. This uses [separating hidden overlap information](https://github.com/eliottcassidy2000/math/commit/c41552aa9111869224b2988705f389b18d398ee0) and [the first period theorem](https://github.com/eliottcassidy2000/math/commit/cd6805b9742d2f1778af9071f5cd1ef5f9eb2d7d), and is about exact stencil multicovers, not the consecutive-prime inequality.
