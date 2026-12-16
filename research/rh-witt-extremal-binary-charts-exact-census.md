# Exact census of extremal fully oriented binary Witt charts

The [four-step capacity theorem](https://github.com/eliottcassidy2000/each-problem/blob/9be5f1347890613b17cb1af594a46729568841c3/rh/exact-one-zero-binary-tap-capacity-arf-four-clock.md) determines the maximum number n of taps of rank r when K_ii=1 and K_ij+K_ji=1. It also implies an exact count of **labeled matrices K**, not just of quadratic frames.

Let O_r be the isometry group of Q(x,y)=x·y on F₂^(2r), and let g_r=|GL_r(F₂)|=∏_(i=0)^(r−1)(2^r−2^i). The number of labeled binary matrices attaining capacity at rank r is
    |O_r| / (h_r g_r),
    h_r = 1,2,6,1 according as r≡0,1,2,3 mod 4.
The group size can be computed with O_0 of size 1 and
    |O_r|=(2^r−1)(2^(r−1)+1) 2^(2r−2) |O_(r−1)|.
The first three counts are 1, 2, 240. The 240 at width three counts all labeled 7×7 matrices, rather than the choices of line assignment on a fixed set of named binary points.

**Proof.** A full-rank factorization K=L U packages row and column coordinates as quadratic frame vectors z_i. The frame conditions are Q(z_i)=1 and polar product 1 between distinct vectors. All labeled extremal frames form one orbit under O_r. If r≡0 or 3 the first 2r vectors form a basis; the quadratic form on it is prescribed, and any extra vector is their sum. The stabilizer is trivial.

Otherwise the first 2r−2 vectors form a nonsingular subspace W with prescribed form. The last vector is their sum plus a vector c in W-perp, by the prescribed pairings. If r≡1, the complementary plane is split and c is its unique anisotropic vector. If r≡2, the complementary plane is anisotropic and c=0 (there is no other isotropic vector). The complementary isometry groups have sizes 2 and 6 respectively, and in either case all of the group fixes the last vector. Any isometry on W extends by an appropriate identification of the two complementary planes, proving the orbit and stabilizer assertions. This includes width one.

Every realized matrix K has rank exactly r because the preceding width has strictly smaller capacity. The full-rank matrix factorization has exactly g_r choices: two such factorizations differ by one invertible change of channel basis. Counting frames and dividing by this factor gives the formula. For the recurrence, the number of nonzero isotropic first vectors is (2^r−1)(2^(r−1)+1) by counting solutions of x·y=0. Each has 2^(2r−2) isotropic partners pairing to one: adding the first vector toggles the quadratic value among all partners. The complementary plane removal leaves a split space, which gives the recurrence by counting ordered hyperbolic bases.

This is a census of the marked tournament matrices, not a count of their isomorphism classes. A single quadratic-frame orbit does not imply a single tournament orbit because general isometries of Q need not preserve the ordered row/column contractions that form K. No asymptotic arithmetic height estimate follows.
