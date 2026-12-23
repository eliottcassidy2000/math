# Cycle 094 — exact diagonalization of the ramified corank clock and marked conditioning

Manifest 000094 title only, independent finite matrix probability. Roots: [paired-domain-wall Markov transfer](https://github.com/eliottcassidy2000/math/commit/4d22690b05baf1a997ea9b9eeb279b60aaa1a93f), [paired tournament Markov chain](https://github.com/eliottcassidy2000/math/commit/e731955dbd5d1ba79e7be45b369c88d198550181), [Catalan alternating-binomial lift](https://github.com/eliottcassidy2000/math/commit/cba46467ae058c95d2bf234209aa6cfe0572c506). Extends 093 from absorption rate to exact eigenbasis and every marked r-defect clock.

Let t=p^-1, Q_j=prod_(i<=j)(1-t^i). Corank-chain transition for dimensions d×(d+c) is
   T_c(d,e)=t^(e(e+c)) Q_d Q_(d+c)/(Q_e Q_(e+c) Q_(d-e)), 0<=e<=d.
For each integer r>=0 define f_r(d)=0 when d<r, else
   f_r(d)=Q_d Q_(d+c)/(Q_(d-r) Q_(d+c+r)).
Then the following exact POINTWISE identity holds:
   T_c(d,e) f_r(e) = t^(r(r+c)) f_r(d) T_(c+2r)(d-r,e-r)
for d>=e>=r. Proof: cancel Q_e and Q_(e+c), shift e->e-r, use e(e+c)=(e-r)(e-r+c+2r)+r(r+c). This exhibits an exact positive coordinate repair, not merely comparison of survival rates.

Summing gives eigenfunctions f_r with eigenvalues t^(r(r+c)), for r=0,...,n. Lower triangular matrix f_r(d) has nonzero diagonal, so complete eigenbasis; all eigenvalues distinct. Hence EXACT moments E[f_r(D_h)]=t^(hr(r+c)) f_r(n) for arbitrary finite height; these recover full corank distribution by backward triangular inversion. At n->infty, f_r(n)->1, moments t^(hr(r+c)). This is a finite arithmetic analogue of a marked rank filtration whose r-th grade evolves at exact quadratic rate.

Even stronger: the f_r-weighted path law conditioned by endpoint weighting f_r(D_h) is precisely the shifted unweighted chain with initial n-r and asymmetry c+2r. For every surviving path e_0,...,e_h all >=r, product of pointwise identities telescopes the f_r factors. This is a Doob transform (defined by the displayed weighting) that reassigns two excess dimensions per kept defect, with no approximation. It proves exact preservation of all path distributions under the weighted conditioning, not only endpoint moments.

Explicit uniform survival asymptotics: f_r(d) is increasing in d>=r (each paired product factor (1-t^(d-i))/(1-t^(d+c+i+1)) increasing), 0<f_r(r)<=f_r(d)<=1. Then for any fixed r>=1, uniform in n>=r,
   P(D_h>=r)= t^(hr(r+c)) f_r(n)/f_r(r)
              + O_(p,c,r)(t^(h(r+1)(r+1+c))).
Indeed the moment at r+1 bounds P(D_h>=r+1) by dividing by f_(r+1)(r+1), and the r-moment differs from f_r(r) P(D_h>=r) only on this tail. f_r(r)=Q_r Q_(r+c)/Q_(2r+c). For n->infty the leading coefficient is Q_(2r+c)/(Q_r Q_(r+c)). At r1 binary square this is3/2, giving P(D_h>=1)~(3/2)2^-h. For finite n the same leading factor is multiplied by (1-p^-n)/(1-p^-(n+c+1)). All sign-inertia survival strata of 092 now have explicit sharp constants and error gaps.

The identity explains why after a persistent defect is marked the remaining chain has altered asymmetry rather than a simple deleted coordinate. It is a precise local matrix descent and marked transport model, not proof of Collatz integer descent or global Frobenius compatibility.
