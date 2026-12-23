# 209: Anisotropic support-cylinder growth by weighted monomial charge

Source [growth.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000209-or-probabilistic-degree-real/tex/growth.tex), facts and OR proof reread (full source in earlier pass). Its Gaussian/Gram projection proof gives E_R mu(B^R)<=exp(3k eta^(1/3))mu(B) for support B of degree-k multilinear real polynomial Q, with independently free coordinates of common probability eta. Here we give a named-coordinate strengthening that charges the actual heaviest monomial rather than the total degree times the worst coordinate.

Let R contain coordinate i independently with probability eta_i in [0,1]. Define
W(Q)=max_{monomial S with nonzero coefficient in Q} sum_{i in S} eta_i^(1/3).
Then
E_R mu(B^R) <= exp(3 W(Q)) mu(B).
For Q identically zero the bound is immediate. It is useful when large freeing probabilities meet few variables of any single monomial, even when ordinary degree is large. The homogeneous bound returns as a special case.

## Weighted Hilbert filtration

Choose rho_i in (0,1), t_i=(1-rho_i)/(1+rho_i), a_i=-ln t_i. Assign a Walsh character chi_S weight d(S)=sum_{i in S}a_i, and set A=max monomial S of Q sum_{i in S}a_i. Let P_u be the span of characters of weight <=u, N(u)=dim P_u. Multiplication by Q maps P_u into P_(u+A), since products take symmetric difference and the top weight cannot exceed the sum. The rank h(u) of the restriction P_u to B equals dim(Q P_u); project onto this space as in the source. It has support B and lies in P_(u+A), whose projection has constant diagonal 2^-n N(u+A). Thus h(u)<=mu(B)N(u+A).

Take w(S)=exp(-d(S))/Z, Z=prod(1+t_i), and v_x(S)=sqrt(w(S))chi_S(x). Now inner products equal prod_{i:x_i!=y_i}rho_i, and E v_x v_x^T=diag(w). Write Pi for projection on the span of v_y for y in B, g(x)=||Pi v_x||². The principal submatrix at d(S)<=u has trace at most h(u), so using the integral e^-d=integral_d^infty e^-u du yields
E g <= mu(B)/Z * integral_0^infty e^-u N(u+A)du <= exp(A) mu(B).
Here the final substitution uses integral_0^infty e^-u N(u)du=Z. No integer weights or degree rounding are required.

## Overlap of minimal witnesses

For x in B^R choose an inclusion-minimal flip set S subset R taking x into B. Restriction of Q to that subcube is nonzero at exactly one point, so its multilinear expansion in the free bits has a nonzero term containing all of S. Thus S is contained in an original monomial of Q (translation and fixing variables cannot introduce a variable to a monomial that did not contain it). Let sigma=Pr[x in B^R] and take u=E[1_{x in B^R}(prod_{i in S}rho_i^-1) v_(x^S)]. Then inner product with v_x equals sigma. Independent R' and witness S' give norm square <=sigma * max_{monomial U} prod_{i in U} beta_i, beta_i=1+eta_i(rho_i^-2-1), by replacing S' by R' in the intersection and averaging independent coordinates. The source's Cauchy-Schwarz step proves sigma<=g(x) max_U prod beta_i.

Now set s_i=eta_i^(1/3), rho_i=tanh s_i. Then a_i=2s_i and beta_i=1+eta_i/sinh²s_i<=exp(s_i). Thus A=2W(Q), max log product beta<=W(Q). Combine with the preceding expectation bound. Zero eta_i are obtained by continuity as positive probabilities decrease to zero.

Three archive roots: [named near-rim rule90/150 trace](https://github.com/eliottcassidy2000/math/commit/3ceb68bf8435e2beb932f9b74f89ddf4bcee8d57), [marked-cell masses dyadic deletion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-exact-marked-cell-mass-dyadic-deletion.md), [crossed integer count tie](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crossed-register-slope-resolves-integer-recovery.md). This strengthens the source's support expansion step, but the actual prime signs and true-prime adjacency in Gilbreath do not follow from independent free-coordinate probabilities. Compare Hardy's named boundary error distance: both distinguish which variables can be simultaneously freed rather than relying on the size of a whole Pascal triangle.
