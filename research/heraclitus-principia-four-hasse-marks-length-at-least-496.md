# Four Hasse marks require at least 496 digits at the critical moment

[Euler's all-order threshold](https://github.com/eliottcassidy2000/math/commit/b9b8e23a4b9c5b5058ffd1ffcde828ba87657307) gives q=709,961 for four vanishing Hasse marks in the public Principia signed carry model. [Kaczynski's cubic-order bound](https://github.com/eliottcassidy2000/math/commit/5d1747f1e68d44ab59c254283fa6c68b5145e705) and [Euler's matching 242-digit witness](https://github.com/eliottcassidy2000/math/commit/f23708f8c290037ed28a0fed025adec862f23df8) close the three-mark case. At four marks the following integer certificate excludes lengths through 495, not the existence of a length-496 witness.

Reverse the carry list, taking y_0=b=17^4=83521 and y_L=0. Equivalence up to sign follows because the nonzero terminal carry must be a multiple of 17^4 and is at most floor(2q/17)=83524 in absolute value. The digit differences e_j=81 y_j-64 y_{j+1} have cap D=1419922 and kill all polynomials in j of degree ≤3. Shorter words can be padded next to the zero end without changing that, so set L=495. The weighted sum by w_j=(64/81)^j/81 telescopes to b.

Subtract the cubic through weight values in columns 47,171,323,447 and call the residual R. These choices are near the four rescaled roots of the Chebyshev polynomial of the second kind U4, used here only as a search seed; the certificate does not use an optimality claim about them. On j<47 the coefficient of each variable y_j after expansion is nonpositive (including the last one, y_47). Thus replace these carries by their simultaneous minimum envelope, obtained directly from the digit cap with integer rounding and the bound |y_j|≤floor(D/17) from the zero end. Bound the remaining sum solely by D times the absolute residual. The result is strictly below 83520.954587541 < b.

```python
from fractions import Fraction as F
from math import prod
L,b,D=495,83521,1419922
A=(47,171,323,447)
w=[F(64,81)**j/81 for j in range(L)]
r=[w[j]-sum(w[a]*prod(F(j-c,a-c) for c in A if a!=c)
            for a in A) for j in range(L)]
f=A[0]
assert r[f-1]>=0 and all(81*r[j]-64*r[j-1]<=0 for j in range(1,f))
g,T=b,F(0)
for j in range(f):
    u=max(-(D//17),-((D-81*g)//64))
    T+=r[j]*(81*g-64*u)
    g=u
T+=D*sum(abs(x) for x in r[f:])
assert F(83520954587540,10**9)<=T<F(83520954587541,10**9)<b
```

Three archive cross-checks:
- [Two-contact Walsh/aliquot residual](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/adaptive_harmonics_repunit_aliquot_wieferich_20261208.md): a vanishing low-order observable motivates subtracting its polynomial span before budgeting the remainder.
- [Affine order-plateau clock](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/affine_budget_clock_exact_plateau_periods_and_leading_word_memory_20261210.md): the stronger first block uses its named history rather than an independent per-column cap, analogous to retaining the early plateau memory.
- [October dyadic aliquot three-cycle frontier](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/aliquot_dyadic_frontier_20261014e.md): the fixed arithmetic hypothesis makes the last cutoff rigorous without proving the unbounded dynamical problem; here the cutoff is for one moment and an unrestricted digit alphabet, not a pinned-phase Collatz proof.
