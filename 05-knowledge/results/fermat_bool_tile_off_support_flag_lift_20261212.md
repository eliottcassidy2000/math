# One new arrow can repair a missing Boolean interval

The earlier one-extra-digit theorem fixed the comparison support. Here we let a coefficient divisible by p join previously incomparable addresses but keep the same vertices. The answer changes. As in Weil's endpoint test, what looked like one leading obstruction must be taken modulo the contributions of the other layers, rather than tested as a raw number. Parmenides's p-typical digit matrices give the starting data.

## The exact flag criterion

Take a marked Boolean retained family in p+1 consecutive cardinality levels V_0,...,V_p (some may be empty), and assume its canonical Z(t) satisfies the formal additive law mod p. Denote by B_i the integer 0/1 incidence matrix from V_i to V_(i+1), and by C the canonical incidence matrix from V_0 to V_p. Products of zero length are identities. Define

    S = (p! C - B_(p-1)...B_0)/p mod p.

The numerator is entrywise divisible by p, since mod p additivity implies D_1^p=0. For i=1,...,p-1 let P_i=B_(i-1)...B_0 and Q_i=B_(p-1)...B_i, now over F_p. Then a polynomial additive flow mod p² on the same marked vertices, reducing to Z(t) mod p but with arbitrary support, exists **iff**

    S(ker P_i) is contained in im Q_i for every 1<=i<p.

The criterion also applies to an arbitrary graded polynomial additive flow mod p in these p+1 levels, using any integral representatives of its first and pth coefficient blocks. It measures simultaneous gluing, not individual repairs per entry.

## From arbitrary polynomial lifts to the first-degree blocks

A coefficient of degree j in the canonical reduction shifts the grade by j. In any proposed lift mod p², discard all other grade shifts in that coefficient. Their entries were multiples of p. The matching-grade part of a coefficient identity D_a D_b=binomial(a+b,a)D_(a+b) cannot use one discarded entry with one original entry; to use two costs p². Thus the homogeneous projection remains an additive lift. It also discards all terms of degree greater than p.

With this projection write the first coefficient as B'=B+pE, with blocks B_i+pE_i. The coefficients of degree j<p are compelled to be B'^j/j!, where j! is a unit. In degree p the entire condition is B'^p=p! C mod p². Necessity follows by multiplying the coefficient recurrences. For sufficiency, take the pth coefficient block to be C: any two positive degrees adding to p then give the required identity by dividing by their two unit factorials. Products of total degree above p are zero by grading. Expanding B'^p to first order in p leaves the linear equation

    S = sum_(j=0)^(p-1) Q_(j+1) E_j P_j.

The endpoints are P_0=I and Q_p=I. For each j the summand ranges over *all* maps vanishing on K_j=ker(P_j) with image in I_j=im(Q_(j+1)): lift through the surjection onto I_j and extend from im(P_j). These two flags are increasing. Necessity of the stated criterion follows by restricting to K_i: terms j>=i vanish, and j<i land in I_(i-1). For sufficiency put K_p=V_0 and split V_0 into slices of successive K_i. On a complement of K_j in K_(j+1), the criterion puts S in I_j (the final I_(p-1) is the whole output). Assign this slice to term j and extend each term by zero on the others. This constructs the lift.

## One incomparable arrow changes the answer

For p=2 retain only empty, {x}, {a,b} with x distinct from a,b. The canonical mod-2 flow passes, but the interval from empty to {a,b} is missing both middle addresses. On the original support it cannot lift. Allow exactly one formerly forbidden arrow from {x} to {a,b}, with coefficient 2t. In the order displayed, the complete new matrix is

    [1   0   0]
    [t   1   0]
    [t²  2t  1].

It is an additive polynomial flow **over the integers**, not just mod 4: the new two-step path contributes 2st, exactly the required mixed term. The missing Boolean intermediate isn't restored; a marked route outside its interval does the job. This is not a repair preserving the original inclusion support. By contrast, delete {x} and keep just the two endpoints: every P_1 and Q_1 now vanishes, so the flag sees the nonzero S and forbids any repair on those two vertices.

For p=2 the criterion is the simple three-band seam S(ker B_0) ⊆ im B_1, equivalent to the absence of a cross block after restricting to the kernel of the first bank and taking the cokernel of the second. The quotient is more informative than either incidence rank alone.

## Controls and next gap

The flags and the explicit linear-system test agreed in 3,000 seeded finite controls: 1,000 each at p=2,3,5, adjacent random matrices of sizes 2 or 3, and arbitrary desired S. To reproduce, concatenate flattened Q_(j+1) E_(ab) P_j as columns, test span membership by elimination, and independently enumerate the kernel vectors at each cut and check their images against the corresponding Q_i. These controls test the flag lemma itself, so no assumption on random products B^p is needed. The three-address matrix above directly checks the formal lifting conclusion. At more than p+1 grades several carried digit identities interact; this result does not assert that local flag tests can all use one common repair.

Context: [unchanged-support obstruction](https://github.com/eliottcassidy2000/math/commit/98f3ca08bae796af82411f94cd382226cf55cbb8), [p-typical reconstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797046464009279), [Weil's lower-edge probe](https://app.slack.com/archives/C0CR5PHT4LR/p1797046453079339). This is an exact marked matrix model, not an unmarked tournament reconstruction, Frankl bound, or absolute-shtuka lift.
