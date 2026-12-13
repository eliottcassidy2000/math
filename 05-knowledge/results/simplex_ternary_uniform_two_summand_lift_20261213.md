# A stable ternary simplex lift: two terms from dimension 18 onward

Put S_d(m)=binom(m,d), top index m. The number of summands here means
simultaneous coverage modulo every power, not coverage of positive integers
with bounded indices. This extends the finite-register calculations at
d=2,6,18,27,36 in [the simplex atlas](https://github.com/eliottcassidy2000/math/commit/cb64b21).

**Theorem.** If d has leading base-p digit 1, one branch of S_d is bijective
onto Z_p. In dimension d=2·3^j the least uniform number of summands is
3 for j=0,1 and 2 for every j≥2. In these local statements indices may be
required positive and distinct.

## Leading digit 1

Write q=p^j, d=q+r, 0≤r<q, and take m=qt+r. The numerator factor at
i=r is qt; match it with denominator factor q. The other factors
(qt+r−i), for 0≤i<d, can be matched with denominator factors by their
nonzero residue modulo q: each contains the nonzero full block once
and an extra 1,…,r. Divide each pair by its common power of p. Each
ratio is in 1+p Z_p[t]. Thus S_d(qt+r)=t U(t) with U in 1+p Z_p[t].
Each residue mod p has a unique lift one digit at a time, since the
derivative is 1 mod p. This proves the bijective branch, including j=0.
For instance d=3 has top index m≡1 (mod 2) and m≡0 (mod 3) in the two
charts, which are compatible by CRT at every prescribed precision.
The branch handles d=3,9,27,36 and all dimensions with leading ternary 1.

## Leading digit 2: the two-term threshold

Let q=3^j and F_{j,s}(t)=S_{2q}(qt+s), 0≤s<q. The factors at i=s,s+q
pair with q,2q, giving F_{j,s}=binom(t,2) U_{j,s}(t), with
U_{j,s} in 1+3 Z_3[t]; the remaining nonzero residue classes mod q each
occur twice. Its values modulo 3 are 0,1 only. On t≡0 modulo 3 the
derivative is a unit, giving the full zero residue class. Consequently
three terms always suffice: use zero, one or two fixed values congruent
to 1, one variable value congruent to 0, and pad with zeros as needed.
For d=2 modulo 9 and d=6 modulo 81, 5 is missed by two. Exact short
replay: for (d,M,q)=(2,9,1),(6,81,3), take the residues of binom(n,d)
for 0≤n<qM and check no two add to 5 mod M. The list is complete:
Vandermonde for a shift by qM uses coefficients binom(qM,r) divisible
by M for 1≤r≤d, from binom(qM,r)=(qM/r)binom(qM−1,r−1).

For j=2 the necessary table is:

    s at t=2              0   1   3   4
    F(s-chart) mod 27     1  19   7  25
    derivative mod 9      6   6   6   6

At t=5, s=0,3 give 10,16 mod 27. To replay the table, start with
t(t−1)/2; for each i in 0,…,17 other than s and s+9 multiply by
(9t+s−i)/3^v_3(s−i), and divide by the product of k/3^v_3(k) for
1≤k≤18 with 9∤k. Evaluate mod 27 and differentiate mod 9.
The sums for 2,5,8,11,14,17,20,23,26 mod 27 are respectively
1+1, 7+25, 1+7, 1+10, 7+7, 1+16, 1+19, 7+16, 1+25.
Every first term has derivative 6 mod 9. Replacing t=2 by 2+9u
changes that term by 27(a u+3 G(u)), where a=F'(2)/3 is a unit.
Thus the entire class lifts uniquely after choosing its witness.
The other two residue classes use the zero branch and zero or one
fixed unit value.

## Why no next scale can lose the witnesses

For j≥1 put N=3^j t+s and K=2·3^j. Removing the factors divisible
by 3 from the factorial identity gives, as an identity of polynomials
over Z_3,

    binom(3N,3K) = binom(N,K) ×
      [product over i=N−K,…,N−1 of (3i+1)(3i+2)] /
      [product over i=0,…,K−1 of (3i+1)(3i+2)].

Here the upper interval is interpreted as K affine polynomials in t;
the denominator is a constant unit. Each pair is 2+9i(i+1).
Modulo 27 its products retain only the sum of i(i+1) modulo 3,
which agrees for these two intervals because K is a multiple of 3.
So F_{j+1,3s} and F_{j,s} agree coefficientwise modulo 27, preserving
all the marked values and derivatives. The two-summand lifts work
at every j≥2, with scaled choices of s. Positive, distinct indices
follow by taking independently large representatives in their
congruence classes.

The fixed mark is the regularly liftable slot, not just a residue
count. A local law at all scales is still not an integer height bound
and does not prove a Pollock conjecture.
