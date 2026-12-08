# The RH prime area, Möbius inversion, and the reciprocal quartic

This connects the [first-prime lower bound](../grh_first_prime_lower_bound_20261208/README.md) to the unweighted prime-counting error and our [signed multiplication wedge](https://github.com/eliottcassidy2000/math/commit/e299cef524028c85e5414f1eac417e7d29a6855b). The new equivalences concern ordinary RH. They do not prove the equivalent inequalities unconditionally.

## 1. An exact transfer from the weighted area to pi minus li

Use Li_2(t)=integral from 2 to t of du/log u; the usual li differs by a constant, harmless at this scale. Put

    A(X)=sum_(p<=X)(X−p)log p,
    E(X)=A(X)−(X−2)^2/2,
    B(X)=integral_2^X (pi(t)−Li_2(t)) dt.

The signed measure on [2,infinity) is dmu=d theta−du, with its prime atom at 2 retained. Then E(X)=integral (X−u)_+ dmu and B(X)=integral (X−u)_+/log u dmu. For K(u)=(X−u)/log u on [2,X],

    B(X) = E(X)/log X + integral_2^X E(u) K''(u) du,
    K''(u) = 2/[u(log u)^2]
             + (X−u)/u² [1/(log u)^2+2/(log u)^3] >= 0.

This is Taylor's formula with integral remainder for K at X, integrated against dmu; it tracks the boundary prime automatically. The positive kernel is significant: dividing by log X alone is an approximation, but the exact additional read has one sign.

Under RH the earlier integrated formula gives E(X)=O(X^(3/2)). Split the last integral at sqrt(X) to obtain O(X^(3/2)/(log X)^2). In particular, with C=2+gamma_E−log(4pi),

    − B(X) log X / X^(3/2) >= 2/3−C−o(1) > 0.6204−o(1).

Thus ordinary RH predicts the integral is eventually negative, even though the pointwise pi(x)−li(x) changes sign infinitely often (Littlewood's theorem; see [Skewes's paper](https://mwolf.pracownicy.uksw.edu.pl/Skewes1955.pdf)). The square-prime bias wins only after this integration.

The dyadic prime-window inequality transfers as well:

    [log(2X) B(2X) − 4 log X B(X)]/(2X)
       = [A(2X)−4A(X)]/(2X) + O(sqrt(X)/log X)   (on RH).

The harmless baseline difference from (X−2)^2 is O(1) after division. The left-hand read has the same positive leading lower margin as the weighted window. Also, if H(X)=A(X)/X² and P(X)=[A(2X)−4A(X)]/(2X), the exact telescoping identity is

    sum_(j>=0) P(2^j X)/(2^j X) = 2(1/2−H(X)).

It follows by the prime number theorem at the infinite endpoint. The local dyadic sign and the total area deficit are different reads of the same telescope.

## 2. Why both unweighted sign tests detect an off-line zero

For Re(s)>1 let

    F(s)=sum_p p^(−s)−integral_2^infinity u^(−s)/log u du.

The Mellin transform of B(X)/X is F(s)/[s(s+1)]. Its derivative before division satisfies

    F'(s) = zeta'/zeta(s)
            + sum_(p,k>=2) (log p)p^(−ks) + 2^(1−s)/(s−1).

The prime powers are holomorphic on Re(s)>1/2, and the real pole at s=1 cancels. Thus F continues holomorphically locally along the real axis there. At an off-line zero rho of multiplicity m, however, F(s)=m log(s−rho)+a locally holomorphic term on a slit region. The logarithmic singularity cannot be removed. A sign condition on B forces the Mellin transform's abscissa to be at most 1/2, by Landau's positive-tail argument from the earlier note, contradicting that singularity.

For the dyadic unweighted read above the transform is (2^s−2) times the negative derivative of F(s)/[s(s+1)], since multiplying by log X differentiates the Mellin transform. The support below 2 contributes nothing. A nontrivial zero with Re(s)>1/2 gives a nonzero simple-pole term (and possibly a logarithmic term) in this read; the factor 2^s−2 cannot vanish at it since Re(s)<1. Along the real axis to the right of 1/2 the transform is still regular. Thus eventual nonnegativity of this dyadic read forces RH by the same argument.

The resulting equivalent statements use **all sufficiently large real X**: eventual nonnegativity of A(2X)−4A(X); eventual nonpositivity of B(X); eventual nonnegativity of log(2X)B(2X)−4log X B(X). This is not an equivalence with pointwise pi<=li, and not a claim about a single unsmoothed dyadic subsequence.

## 3. Two different Möbius operations, one exact bridge

Arithmetic Möbius inversion gives pi(x)=sum_(k>=1) mu(k) J(x^(1/k))/k with J(x)=sum_(p^k<=x) 1/k. Equivalently, initially on Re(s)>1,

    sum_p p^(−s) = sum_(k>=1) mu(k) log zeta(ks)/k.

That is the inversion which separates first primes from prime powers. Its k=2 subtraction is the square bias in the area criterion; it is not a phase fluctuation to be averaged away. In Re(s)>1/2 the k>=2 part is single-valued and analytic, while log zeta(s) changes by 2pi i times the multiplicity when carried around a zero. The prime-counting layer therefore sees logarithmic monodromy. Taking a logarithmic derivative (the log p weighting) turns the winding into a pole. The reciprocal 1/zeta(s), the Mellin/Dirichlet transform of the Möbius function, instead has a pole of order m at a zero of multiplicity m. These are three distinct readouts of the same location.

Conformal Möbius change of coordinates is a different operation. Put w=(rho−1)/rho. It takes the open right half of the critical strip to the unit disk and the critical line to its boundary (this is the coordinate in [Li's criterion](https://websites.umich.edu/lagarias/doc/bombieri.pdf)). Reflection rho->1−rho becomes reciprocal w->1/w, and conjugation remains conjugation. Their commuting orbit generically has four members and gives the real reciprocal quartic

    Q(T)=(T−w)(T−1/w)(T−bar(w))(T−1/bar(w)).

With Y=T+1/T the reduced quadratic is

    Q(T)/T² = (Y−u)(Y−bar(u)),
    u=w+1/w=2−r,   r=1/[rho(1−rho)].

Because zeta has no nontrivial real zeros, the reduced discriminant is exactly −4(Im r)² and vanishes iff rho lies on the critical line. In that case |w|=1 and Q is the square of a real quadratic with reciprocal unit-circle roots. That is a literal quartic mechanism: first fold by reciprocal, then test which conjugate sheets coincide. It does not give a quartic formula for the locations of all zeros.

The 1/8 wedge in the signed modular multiplication table also uses swapping its two input coordinates. For the centered zeta zero picture the two exact involutions alone yield a fundamental quadrant, not an eighth wedge. An extra swap of real displacement and height would exchange an unbounded ordinate with the bounded real offset in the strip; it is not a global zeta symmetry. On the Riemann sphere the Möbius coordinate changes the shape of the same four-orbit, not its group.

## 4. A relational second moment that measures the missing axis

Count zeros with multiplicity and write lambda_n for the Li coefficients with their standard symmetric convention. Absolute convergence of the next sums and reflection give

    sum r² = 8 lambda_1 − 2 lambda_2,
    D = sum (Im r)²
      = (sum |r|² − 8 lambda_1 + 2 lambda_2)/2.

Indeed r=1/rho+1/(1−rho), so r²=1/rho²+1/(1−rho)²+2r; use sum r=2 lambda_1 and sum 1/rho²=2 lambda_1−lambda_2. The nonnegative D vanishes iff RH holds. It identifies exactly the extra datum needed beyond these Li combinations: a modulus second moment, not a second copy of the signed square. Since |Im r| <= |gamma|^(−3) for |gamma|>=1, verifying RH up to T makes the unknown defect O(log(2T)/T^5), by zero counting. Tiny is not zero, and numerical quartic near-degeneracy at high ordinates cannot close the argument.

The common pattern is precise but limited: Mellin continuation retains winding, the Möbius sphere chart retains the pairings, and the unweighted area retains the square bias. A proof must establish an actual sign or force D=0; matching the visible symmetries alone does neither.
