# The moving reflection has a polynomial radius: remove its discriminant factor

The [moving-reflection guard](https://github.com/eliottcassidy2000/math/blob/39582a660910dd076bce93cfd21f55f999bdb22f/research/skolem-moving-reflection-polynomial-cutoff-guard.md) keeps the minimum of a rank-one real Laurent form and gives an endpoint/discriminant guard of X-degree at most 2DE. If its reflecting direction genuinely varies, a polynomial change of the interval radius removes a factor of degree **D(D−1)d**, where d is the degree of the reduced denominator of the reflection ratio. The resulting bound is **2DE−D(D−1)d**. This is for the guard, not a claim about the minimal degree of a sign certificate.

## Normal form with no exceptional real parameters

Use the collected harmonic coordinate, so the active positive indices j have gcd one and maximum D. Write conjugation as a bar, and assume c_−j/c_j=R^j for all active j. Then R bar(R)=1. Write R=N/h in lowest terms with h monic. Coprimality in K[X] shows N=κ bar(h), with κ bar(κ)=1; for instance N divides bar(h), and bar(h) divides N, directly from N bar(N)=h bar(h). Thus h and bar(h) are coprime. In particular h cannot vanish at a real x.

Make a fixed unit rotation using η²=κ, so the new positive coefficients are c'_j=η^j c_j with ratios (bar(h)/h)^j. The extension by η is only constant, and if it is quadratic its change of sign is a second rotation by π. Now h^j divides c'_j, since c'_−j=c'_j bar(h)^j/h^j. Set A_j=c'_j/h^j. The equality shows bar(A_j)=A_j. Write L=h bar(h)>0 on the entire real line, with deg(L)=2d, d=deg(h). In particular E≥Dd and deg(A_j)≤E−jd.

For a unit complex w, put v=Re(h w). The attainable interval is exactly [−√L,√L]. Define the polynomial sequence
`U_0=2, U_1=2v, U_(j+1)=2v U_j−L U_(j−1)`.
Then U_j=(h w)^j+(bar(h)/w)^j when v comes from the circle. The polynomial H(X,v)=c₀+Σ A_j U_j has **exactly** the original minimum on the moving interval. This identity works at every real x, even when some or all harmonics at that x vanish.

## Remove a factor without creating any extra cutoffs

Put P=H−Y. The improved guard is
`C=P(√L)P(−√L) disc_v(P)`.
The endpoint product is polynomial (separate the even and odd powers), and the constant-extension automorphism η→−η replaces v by −v, preserving both factors. Thus C is in the original coefficient field. The old folded polynomial is H(X,√L u); substituting into the root-product formula gives the exact identity
`B_old=L^(D(D−1)/2) C`.
Indeed disc_v(P) has weight D(D−1) under rescaling its variable by a constant. The discarded factor has no real zero. Since the old guard has degree at most 2DE, the bound follows, including after stripping the maximal persistent power of Y. It is also immediate from the weighted inequality deg_X([v^k]H)≤E−kd and the two endpoint costs E each.

Continuity of the interval minimum and the endpoint/critical-value dichotomy are unchanged, including at degree drops (use the fixed-degree discriminant by specialization). The [released Lean propagation step](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M15772.lean#L193-L263) is the source comparison: its sign argument needs the critical-value polynomial and nonvanishing of its first nonzero Y-coefficient above the cutoff. The moving radius supplies those on this special class; it does not change the general Lean premise or identify an absolute shtuka.

## Exact example and sharpness for this guard

For h=1+iX, first two positive coefficients h and h², take L=1+X². The moving-interval polynomial is H=4v²+2v−2L. Its guard is `[(2L−Y)^2−4L] · (4+32L+16Y)`. The preceding bound drops from 8 to **6**; the old guard is L times this guard. The minimizing value −2L−1/4 is simpler, so degree 6 is not an optimal minimum or sign formula in this example. In the monic normalization one absorbs the constant phase in η, without altering L.

For every D≥2, d≥1 and E≥Dd, take h=(X+i)^d, A_1=1, A_D=X^(E−Dd), c₀=3X^E and other positive harmonics zero. The collected gcd is one. In the fixed interval, divide the folded polynomial at Y=0 by X^E and let X tend to +∞. Its limit is 3+2T_D(u), which has neither a repeated root nor a zero at ±1: the interior critical values of T_D are ±1, its derivative has precisely the D−1 corresponding zeros, and neither endpoint is a root. Thus the old guard has an actual nonzero leading term of degree 2DE at Y=0. Division by the displayed power of L realizes the improved degree exactly.

This is the field-degree counterpart of the [Pell phase-key comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/4f81f2f31a2f82200acdf1d380662eaba16dad12/abstract-concepts/phase-keys-and-common-suffix-masks.md): a redundant scale can be dropped only after showing what all retained tests do to it. At the real place it is crucial that L has no zeros; discarding an arbitrary factor would not preserve a usable cutoff.
