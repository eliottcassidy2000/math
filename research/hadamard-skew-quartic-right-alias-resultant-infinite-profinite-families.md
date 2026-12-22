# A factorization-free right-alias criterion and infinite profinite countermodels to scalar wheels

2026-12-22, Hadamard. Generalizes [Parmenides's exact two-alias example](https://github.com/eliottcassidy2000/math/blob/df62c2c3d71b8a1b6f3a0f5b5942f2362c9e0667/research/fermat-5431-6487-prime-mark-profinite-obstruction.md). It explains why the completed [16384 coefficient fence](https://github.com/eliottcassidy2000/math/blob/6e7348876536c32167db4c20695c37b51efd1baf/research/hadamard-fermat-complete-fence-16384-final-unit-locks.md) needed global unit marks. This is not a new Fermat factor or a prime conjecture proof.

## The universal polynomial identity

Fix a=2^r≥2, x=2^k, b odd and positive. Let
```
D_b(T)=T^4+aT^3+bT²−aT+1,
f(t)=t³+at²+bt−a,
q_-(t)=1+axt,
q_+(t)=1+ax(a(b+t(t+a))x−t−a).
```
Direct expansion gives the literal polynomial identity, with no congruence:
```
q_-(t) q_+(t)=D_b(ax)+a³x³(f(t)−ax).
```
Suppose a positive **odd** rational-alias numerator t_0 satisfies f(t_0)=ax. Equivalently t_0 | x+1 and b=a(x+1)/t_0−t_0(t_0+a). The physical s=t_0/a is nonintegral. In fact any rational solution of the original cubic in s gives an integer t=as by the monic rational-root theorem. An even t with 0<v_2(t)<r has v_2(f(t))=v_2(t)<r, so all nonintegral rational s have t odd and denominator exactly a in lowest terms.

**Theorem (right side).** There exists s in the profinite integers with a²s³+a²s²+bs−1=x and q_+(as) a profinite unit if and only if
```
gcd(q_+(t_0), G)=1,    G=3+a² b x²−2a²x.
```
This test does not factor the enormous candidate q_+(t_0).

Proof: at any odd p not dividing q_+(t_0), use the exact local alias t=t_0. At p dividing q_+(t_0), D_b(ax)≡0. The polynomial identity implies that the only possible root with q_+ a unit must be t_* = −1/(ax). This is indeed a root modulo p, by the same identity. Moreover q_+(t_*)=a²x² f'(t_*)=G modulo p. If G=0 there is NO right-prime-safe root: every other root must have q_+=0, and t_* itself fails. If G≠0 then t_* is simple and thus lifts to a p-adic root keeping q_+ a unit. At 2 solve directly for s, whose polynomial derivative is odd everywhere; the required value has a unique 2-adic solution and q_+(as) is odd. Combine all local roots in the product of the Z_p. This proves both directions, including arbitrary prime-power wheels. For each fixed b, any finite wheel also accepts arbitrarily large k' in a progression extending k, since odd-prime powers use the period of doubling and the dyadic branch always has a solution.

The left-side criterion is intrinsically different. At p|q_-(t_0), t_0≡t_*, and one needs a root of the quadratic quotient distinct from t_0 modulo p. The exact discriminant of the other roots of f(t)−ax is
```
Δ=(C_t−4q_-(t_0))/t_0²,  C_t=[t_0(t_0+a)]²−4a t_0+4.
```
Thus away from C_t and t_0 the condition is the literal splitting character (C_t/p)=+1, while at p|C_t use the actual p-adic square and check a distinct residue. This is the asymmetry: the right alternate is forced by a linear factor, whereas the left needs a genuine quadratic splitting condition.

## Fixed-height resultant reduction and infinite new families

For fixed t=t_0, all odd prime divisors of gcd(q_+(t),G) divide the fixed number t A_t B_t, where
```
A_t=2t^4+a t³+a t−1,
B_t=t(t+a)³−4a(t+a)−8.
```
Indeed at a prime outside t, q_+(t)=0 and G=0 mean the quotient quadratic has roots t and t_* mod p (counting multiplicity). Either t=t_* and ax=−1/t, which substituted in G gives A_t=0; or t+t_*=−a+1/(ax), i.e. ax(t+a)=2, which substituted in q_+(t) gives B_t=0. The case p|t is already in the support. This proves an exact fixed-prime *support* bound, not an equality of valuations.

Consequently the set of admissible exponent clocks with a profinite right alias is periodic for fixed a,t. For example one may take the order of 2 modulo 3t·rad(|t A_t B_t|), which fixes b modulo3 and every prime in the support, including those dividing t. Positive b is just a finite initial cutoff. The code [exact replay](https://github.com/eliottcassidy2000/math/blob/3bb2cc78404c825aec70401e2b6247a2e1d525c2/research/hadamard-skew-quartic-right-alias-resultant-clock.mjs) checked 637 integral numerator examples across all seven dyadic scales r=1..7 and computes these three entire clocks at a=8:
| odd t | eligible k for b≡1 mod3 | excluded right-profinite phases |
|---:|---|---|
|1| k≡0 mod2 | none |
|13| k≡6 mod12 | k≡44 mod130 OR k≡3316 mod10882 |
|109| k≡18 mod36 | none |

In particular **every** k=18+36j, j≥0, gives b=8(2^k+1)/109−109·117, beginning at b6487, and yields a right-prime-safe solution over every Z_p. No integer solution exists for that exact k because the unique positive real root in s is 109/8. The t=13 family begins b161047 at k18 and gives an entirely new infinite different-clock family. The t=1 family is the familiar b=2^(k+3)−1. These three infinite coefficient families exhibit a structural obstruction to coarsening all the necessary arithmetic to a scalar CRT test. They do not assert that the corresponding coefficient has no positive integral solutions at other exponents.

The left branch of the b5431 alias t=3, k11 illustrates the quadratic character obstruction: C_3=997 for a8, while the actual left divisor 49153=13·19·199 has local alternative roots at all three named primes. The left and right proofs explain why one residue bank cannot be substituted for the other.

## Three prior mechanisms

* [August THM-3994 double-resultant collision](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/01-canon/theorems/THM-3994-double-resultant-collision-separates-two-address-and-length-two-seams.md) distinguishes two transverse base addresses from a single doubled scheme. Here the derivative G detects precisely the collapse of the only permitted alternate root into the forbidden factor.
* [December Collatz reciprocity tournament register](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/05-knowledge/results/collatz_reciprocity_tournament_register_and_escape_20261202/README.md) distinguishes a Jacobi sign from all deeper bits. The left side really needs every marked prime splitting in a fixed discriminant, not just their aggregate symbol; the right side resolves its entire local register by a single gcd.
* [Gilbreath 56-step all-prime admissible return](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/research/gilbreath-all-prime-admissible-56-step-return.md) proves a complete local carrier without establishing actual prime adjacency. The t109 profinite family is the analogous arithmetic carrier: perfect local solvability and a nonintegral named real root, so an actual integral unit, class, or height argument has to intervene.

The next step is to characterize fixed t families with no left/right collisions and develop global unit exclusions uniformly across them. The present theorem quantifies precisely the information the scalar wheel does not retain.
