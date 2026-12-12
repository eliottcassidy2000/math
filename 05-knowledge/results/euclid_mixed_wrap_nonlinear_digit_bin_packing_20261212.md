# Exact nonlinear probe dimension for a p-power coefficient box

Let K have characteristic p. In the source K[t_1,...,t_r]/(t_i^{L_i}) assume every L_i is a power of p. Fix a nonzero surviving monomial t^a, so 0≤a_i<L_i. Allow arbitrary polynomial substitutions into rectangular truncated output rings K[u_1,...,u_m]/(u_j^{B_j}), with chosen B_j. This generalizes [Riemann's monomial bin packing and nonlinear squarefree test](https://github.com/eliottcassidy2000/math/blob/f3b071db6fe1c6dbb5ca07b35abe387f8d070d34/05-knowledge/results/riemann_mixed_frobenius_wrap_curvilinear_blindness_20261212.md).

**Theorem.** Expand each a_i as Σ_j a_ij p^j in base p. The least number of output parameters is the minimum number of bins of strict capacity one for **a_ij pieces of weight p^j/L_i** for each i,j. The whole weight a_i/L_i cannot be split at all for a monomial substitution; arbitrary polynomial substitutions split it exactly at its p-adic digits. For t^a=1 the empty probe suffices.

## Necessity: surviving terms choose witnesses

Write f_i for the image of t_i. The p-power relation f_i^{L_i}=0 implies that each monomial of f_i has at least one coordinate h where its exponent v_h satisfies L_i v_h≥B_h. Indeed in characteristic p its L_i-th power cannot cancel with any different surviving monomial. Use f_i^{a_i}=∏_j (f_i^{p^j})^{a_ij}. Any surviving monomial in the whole product comes from choosing one term per digit piece; in its witness coordinate that term contributes at least (p^j/L_i)B_h. Thus assigning every piece to a witness gives the claimed strict bin capacities.

## Sufficiency: tag the substitutions to avoid cancellation

Let D be an integer larger than all a_i and put δ_i=D^i. Choose a common output cutoff B which is a multiple of Lmax=max_i L_i and so large that B/Lmax exceeds Σ_i a_i δ_i. For all i with a_i>0 put
\[
 f_i=\sum_{h=1}^m u_h^{B/L_i+\delta_i},
\]
and put other f_i=0. Every f_i satisfies f_i^{L_i}=0.

For a feasible digit allocation write e_ih for the integer sum of the digit pieces of i sent to h. Then Σ_h e_ih=a_i without base-p carries. The term with these choices has nonzero coefficient by digitwise multinomial expansion: every digit factorial is strictly below p. In output parameter h, the main contribution is B Σ_i e_ih/L_i. Because it is a multiple of B/Lmax strictly below B, the tags fit in its remaining slack.

A different allocation with different integers e_ih cannot cancel it. In each coordinate the main contributions differ by either zero or at least B/Lmax, larger than all tags; if the main contributions are the same, base-D uniqueness of Σ_i e_ih δ_i distinguishes unequal vectors. All choices with the same e_ih contribute exactly the multinomial coefficient already accounted for. Thus the chosen term survives.

## Exact closed budget

Scale all pieces by Lmax=p^K. Their sizes are powers of p, with integral capacity p^K−1. For each j with some piece of size at least p^j, let V_j be the total volume of these pieces in units of p^j. Then
\[
 m_{\min}=\max_{0\le j<K}\left\lceil\frac{V_j}{p^{K-j}-1}\right\rceil .
\]
Necessity is the capacity of the bins rounded down to a multiple of p^j. Sufficiency is descending greedy: when assigning size p^j, everything already assigned is a multiple of p^j, so the total free slots of size p^j exactly meet that bound. The placements at earlier scales cannot make a difference.

## A strict nonlinear saving

In characteristic 3, ask to retain t_1^5 t_2^5 t_3^5 with each t_i^9=0. Monomial substitutions need three parameters (each weight is 5/9). Nonlinear substitutions need exactly two: the digit pieces are three copies of 1/3 and six copies of 1/9, which fit as 8/9 and 7/9. For a literal witness take output cutoff 1944 on both u,v and substitute
\[
 t_1\mapsto u^{217}+v^{217},\quad
 t_2\mapsto u^{222}+v^{222},\quad
 t_3\mapsto u^{252}+v^{252}.
\]
The coefficient of u^1751 v^1704 in the target product is 1 modulo 3. This is a finite marked compression statement and does not assert a compatible arithmetic descent across primes.
