# Exact heavy-tail moment cutoff of the stationary Smith inspection law (149)

Directory title only: 000149-inner-product-not-in-ac0-parity, tree 7aad1f2c1008420031f7c521b2cfa8700082e690. Independent pure math. [148](https://github.com/eliottcassidy2000/math/commit/1c14f21ec676556c7e58a796a31f3e077d898170) gave the stationary critical-height rescaling Z_epsilon on the random odd-composition Smith profiles:
 P(B=b,R=r)=phi^-b/sqrt5 for b positive odd, 0<=r<b,
 Z_epsilon=p^(r+epsilon/2-b)(1+sum_{j>=2r+epsilon} [z^j]P_b(z)), epsilon in {0,1}.
Here P_b(z)=tr(M(z)^b)-2z^b, M(z)=[[a,c*z],[c,a*z]], a=(p+1)/2,c=(p-1)/2.

Define L_p as the Perron root of M(sqrt(p)), and rho=L_p/p. Then the exact positive moment threshold, for BOTH parity laws, is
    E Z_epsilon^s < infinity iff 0<s<s_p,
    s_p=log(phi)/log(rho).
At equality the moment diverges. Furthermore log Pr(Z_epsilon>t)/log t→-s_p.

## Proof
For fixed b and eps, let w_r be the displayed value of Z and A_b=p^-b P_b(sqrt(p)). Since M(sqrt p) is strictly positive and its spectral radius exceeds sqrt p, the trace and subtraction give A_b~rho^b (the second eigenvalue is smaller in magnitude). In particular rho>1, since each row sum of M(sqrt p) exceeds p.

Swapping the finite sums over j and r yields
sum_r w_r = p^-b sum_r p^(r+eps/2) + p^-b sum_j [z^j]P_b(z) sum_{0<=r<b,2r+eps<=j}p^(r+eps/2).
The first term is bounded independently of b. The second is between fixed positive multiples of A_b after discarding j=0 for eps=1. That discarded normalized coefficient is at most 1; the geometric sum for j>=eps is comparable to p^(j/2) with constants independent of j. Therefore sum w_r is comparable to rho^b, and max w_r lies between C rho^b/b and C' rho^b (enlarge constants for finitely many b).

For s>0 this yields
sum_r w_r^s <= C_s b rho^(bs).
For 0<s<=1, subadditivity of x^s gives the lower bound C_s rho^(bs). For s>=1 Hölder gives C_s b^(1-s) rho^(bs). Sum over odd b with factor phi^-b/sqrt5. Convergence for rho^s<phi and divergence for rho^s>phi follow. At the exact threshold s_p, the lower bound still diverges because s_p<2: for p>=5, min row sum /p >=1+(2/5)(sqrt5-1)>sqrt(phi); for p=3, L_3/p>sqrt(phi) follows directly from its two-by-two characteristic polynomial, or the lower bound L_3 >= (2+2sqrt3+2sqrt(sqrt3))/2 > 4. Thus rho>sqrt(phi), implying s_p<2. In particular b^(1-s_p) has divergent sum over odd b. This proves the endpoint, not just strict inequalities.

For the tail asymptotic, Markov with any s<s_p gives limsup log Pr/log t<=-s_p. Select the smallest odd b for which C rho^b/b>t, where C is the lower bound for maximum. Then b=(log t+O(loglog t))/log rho. At least one r exceeds t and has stationary probability phi^-b/sqrt5; this gives the reverse liminf. No claim of a nonoscillatory Pareto constant is made.

The ordinary mean transition of 147/148 is precisely s_p crossing 1 between 3 and 5, because the field pole z_* solves L(z_*)=p phi. All typical profiles still have exponential height tail; the power-law here is across profiles after critical rescaling. The two distinct notions of rarity must not be conflated. As p→infinity rho~sqrt(p)/2, so s_p~2log(phi)/log(p).

Roots: archived [digit-histogram power-triangle entropy budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/digit-histogram-power-triangle-entropy-budget.md), [entropy-threshold phase lock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entropy-threshold-lattice-phase-lock.md), and [cap-two-wall fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap-two-wall-fibers-constant-stack-entropy.md). Peer fixed-score versus Gumbel tournament extremes similarly distinguish the distribution of marks under different conditioning. Not a proof of a complexity conjecture, Riemann hypothesis, or Gilbreath.
