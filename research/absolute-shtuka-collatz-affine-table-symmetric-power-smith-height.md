# The full symmetric-power Smith clock of an affine Collatz table packet

Status: proved exact integral comparison, including the hidden rational fixed-point height. Connects the odd multiplication-table center to the integral Jordan/Smith work of [Kaczynski](https://github.com/eliottcassidy2000/math/commit/b7f1adf3acc7027abbe366ce01faa1eb79c44412) and [Euler](https://github.com/eliottcassidy2000/math/commit/8fc03a2c2c362224728106e0f91a68acb6705b23). Not a proof of Collatz, Schanuel, GRH, or the existence of an absolute shtuka.

## One integral frame

Let A,D be coprime positive integers with A ≠ D, C any integer, and let the affine map be phi(x)=(Ax+C)/D. A shortcut Collatz word of length k with o odd steps has A=3^o, D=2^k and its earned additive carry C. The signed unhalved center-table packet also fits this framework.

For d≥1 use the homogeneous degree-d basis X^j Y^(d−j), 0≤j≤d. Form the integer comparison matrix

    M_d = pullback by (X,Y) -> (AX+CY,DY) − D^d I.

Its column j has a factor D^(d−j), and its first column is zero. Let g=gcd(A−D,C)>0 and U_j=(A^j−D^j)/(A−D) (a positive integer). The d nonzero Smith factors satisfy:

* At p dividing D, their valuations, as a multiset, are 0,v_p(D),…, (d−1)v_p(D).
* At p not dividing D, their valuations are exactly v_p(g)+v_p(U_j), j=1,…,d.

In particular the **smallest nonzero global Smith invariant is g for every symmetric degree**. The product of all d nonzero invariants (gcd of maximal minors) is

    B_d = D^[d(d−1)/2] · g^d · ∏_(j=1)^d U_j.

This formula includes every finite prime, not merely a fixed modular quotient.

## Proof

The matrix is triangular, with diagonal entries D^(d−j)(A^j−D^j), so its rank is d. At p|D, divide each column j=1,…,d by D^(d−j). The submatrix on rows 1,…,d is triangular with diagonal A^j−D^j, units at p. Hence those normalized columns span a direct summand and the Smith exponents are just the stated D powers.

At p not dividing D, divide the entire matrix by the unit D^d and set a=A/D, b=C/D. If v_p(b)≥v_p(a−1), the affine fixed point b/(1−a) is integral. Substitution translating to that fixed point is an integral unimodular basis change; monomials then diagonalize the difference. For degree j the eigenvalue is a^j−1=(a−1)[j]_a, where [j]_a=1+a+…+a^(j−1)=U_j/D^(j−1). This proves the second formula in that case, including p|A (where all the exponents vanish).

If v_p(b)<v_p(a−1), then a is a unit. Let r_i=phi^i(0) for i≥0 and r_(−1)=−b/a. These are p-integral. Take the monic Newton basis P_0=1, P_j(x)=∏_(i=0)^(j−1)(x−r_i). Its change of basis is integral unimodular. Directly shifting the product gives

    P_j(phi(x)) − P_j(x)
      = [j]_a ((a−1)P_j(x) + b a^(j−1) P_(j−1)(x)).

Divide column j by b[j]_a. The submatrix on rows 0,…,d−1 has unit diagonal a^(j−1) and is triangular; the only other entry in each column is (a−1)/b, also integral. The normalized columns again span a direct summand, giving exactly the claimed exponents. This argument avoids both formal eigenline splitting and nonintegral translation.

Since U_1=1 and gcd(A,D)=1, the least valuation at every prime is v_p(g), including p|D where both are zero. Taking products of local Smith factors gives B_d (every U_j is prime to D). QED.

At an odd p with a≡1 mod p, LTE gives the more explicit staircase v_p(g)+v_p(j); at p=2 it holds if a≡1 mod4. It is crucial that g includes the earned carry C rather than just the scalar multiplier difference.

## The missing marked direction is an actual height, not a vanishing eigenvalue

The rational fixed point is x*=C/(D−A)=P/Q in lowest terms, with Q>0. The rank-d image of M_d has primitive left annihilator

    L_d=(Q^d, P Q^(d−1),...,P^d).

Indeed evaluation on the homogeneous fixed vector (P,Q) multiplies by D^d under pullback, and gcd(P,Q)=1 makes this row primitive. Thus the vector of signed maximal minors of the d nonzero columns is ±B_d L_d: both vectors span the same one-dimensional left nullspace, and gcd of the cofactor vector is B_d. In particular

    max absolute maximal minor = B_d · max(Q,|P|)^d,
    log(max minor / B_d) = d · log max(Q,|P|).

This is an exact local-to-global determinant/height decomposition in a single integral frame. The global Smith charge B_d and the primitive cofactor line separately record the common divisibility and the unscaled fixed point. It does not provide a bound uniform over Collatz words.

## The actual odd-table central four-cell seam

The old [October center-table calculation](https://github.com/eliottcassidy2000/math/commit/28a8e9691c478b94510f88d8433c4e6e65bc0637) identified the cells ±4^-1 at every odd modulus, swapped by 3x−1 and 3x+1. Taking the minus step then the plus step gives phi(x)=9x−2 with fixed point 1/4. Thus A=9,D=1,C=−2 and g=2. At every odd modulus the fixed point is a perfectly legitimate residue, but it is not an integer. The missing dyadic denominator is literally Q=4 on the primitive cofactor line. At d=3 the Smith factors are (2,2,1820), B_3=7280; the largest maximal minor is exactly 7280·4³=465920. The normalized determinant reading of the cofactor seam is 4³. At every dyadic power the local exponents are 1+v_2(j), not the multiplier-only 3+v_2(j).

For a positive shortcut Collatz word A=3^o,D=2^k,C>0, its rational fixed point is a positive integer iff D>A and g=D−A. If those hold, its integer path really has the designated parity word: reducing the fixed-point equation mod2 gives the first requested bit (the constant C mod2 is that bit); the first step is integral, and rotate the word to repeat the same argument until the entire orbit closes. Conversely an actual cycle gives that fixed-point equation. Hence the least Smith factor at *any* symmetric degree is an exact cycle-integrality test paired with the scalar sign inequality. It does not certify descent or exclude unknown words. The old 110 packet phi(x)=(9x+5)/8 has g=1 and fixed point −5: it passes integrality but fails positivity, exactly the ghost rail.

## Exact replay and archive bridges

Independent determinantal-minor checking over all A,D≤7 coprime and distinct, −4≤C≤4, 1≤d≤4 gives 1,224 cases. In each, compute gcd of all k-minors for k=1..d and divide successive gcds to obtain Smith invariants. All local multisets, g, and B_d agree. For example A=3,D=2,C=1,d=4 gives Smith factors (1,2,20,9880). The proof above is independent of the replay.

Three archive splices:
- [October Pascal/Lyapunov stitched central odd multiplication tables](https://github.com/eliottcassidy2000/math/commit/28a8e9691c478b94510f88d8433c4e6e65bc0637): the ±1/4 register is the explicit nonintegral fixed-point test, not a numerical coincidence.
- [Prime-depth migration through signed odd Collatz tables](https://github.com/eliottcassidy2000/math/commit/b5d5f65d564df51f95324674ae261d5570e7cf79): equal local depth needs a leading-digit comparison. Here the joint gcd and primitive normal carry precisely those two distinct budgets.
- [Integral cyclotomic Newton basis for angular Smith factors](https://github.com/eliottcassidy2000/math/commit/c9f993b8f455947eb9e93b2d1c8d74897479fc0b): replace nonintegral spectral splitting with a monic moving Newton frame. The affine case has the exact adjacent factor [j]_a and a translation-dominated row pivot.

The next task is to couple multiple words while carrying their primitive fixed-point line, rather than independently comparing scalar multipliers or local Smith ranks. This is the marked overlap requirement in a concrete arithmetic family.
