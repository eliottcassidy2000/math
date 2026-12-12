# The even Hamiltonian saddle has an exact two-read stability test

Continue [the separation from Brualdi–Li](./hadamard_even_saddle_brualdi_li_not_extremal_20261212.md). The leading 1/r² penalty is sharp at **every** even order, not just r≡2 mod 4. Moreover the best asymptotic rate is characterized by two score reads.

Let D_r be any sequence of strongly connected tournament quotients of even order r→∞. Write k=(r−1)/2, s=D_r 1−k1, and L(D) for the equal-size saddle maximum of the mean log z_i. Put z₀=log(1+1/k). Then
```
r²[L(D_r)−log z₀] → 1
    iff   ||s||²/r → 1/4   and   ||D_r s||²/r³ → 0.
```
The previous score-tilted feasible point gives necessity, including the universal lower bound. The following constructive doubly-stochastic approximation proves sufficiency.

## Start with a two-sided score correction

Assume the two limits, and put P⁰_ij=D_ij/k · [1+(s_j−s_i)/k]. It is a nonnegative supported flow since max |s_i|=O(√r). Its row deficits and column deficits have norms o(r^(-1/2)): multiplying them by k² gives, up to signs, D s−s² and Dᵀs+s² respectively, with squares coordinatewise. Indeed ||Ds||=o(r^(3/2)), Dᵀs=−s−Ds, and ||s²||≤||s||²=O(r). Row and column deficits have equal sums.

Correct them using P_ij=P⁰_ij+D_ij/k·(u_i+v_j). The required linear system has block matrix
```
M = [[diag(D1)/k,       D/k],
     [Dᵀ/k,          diag(Dᵀ1)/k]].
```
Its kernel contains the constant gauge (1,−1). On the perpendicular complement it is uniformly positive definite for large r. To see this, put H=1-perp, and compress the skew part K=(D−Dᵀ)/2 to K_H there. The normalized off-diagonal block D/k differs in operator norm by O(r^(-1)) from J/r+K_H/k (extend K_H by zero on constants): the missing skew part has size O(||s||/√r)=O(1) before dividing by k. The diagonal blocks differ from I by O(r^(-1/2)). The model on the two constant modes has eigenvalues 0,2, while on H⊕H its eigenvalues are ≥1−||K_H||/k≥1−1/√2−o(1) using paired skew singular values. The gauge remains exact under the perturbation. Therefore the solution can be chosen with ||(u,v)||=o(r^(-1/2)). In particular all relative corrections are uniformly o(1), and P is positive on its support and exactly doubly stochastic.

## Translate the entropy to the saddle

The relative edge corrections from u,v have squared sum o(1), since each vertex participates in at most r edges. The initial relative correction (s_j−s_i)/k has squared sum exactly r||s||²/k² (every unordered pair contributes once). The final relative corrections have mean zero by the stochastic row sums and have maximum absolute value o(1). Taylor expansion therefore gives the entropy rate on uniform sites
```
h(P)=−(1/r)Σ_(ij) P_ij log P_ij
    =log k − ||s||²/(2k³)+o(r^(-2))
    =log k − (1+o(1))/r².
```
For every positive w, Jensen on the Perron eigenvector of D diag(w) gives log ρ ≥ h(P)+mean(log w): multiply the rowwise log-sum inequality by the uniform stationary weights of P; the Perron coordinate terms cancel. Thus a saddle-feasible w has mean log w≤−h(P). The map x→log log(1+exp x) is increasing and concave (its derivative decreases), so Jensen once more gives L(D)≤log log(1+exp(−h(P))). This is log z₀+(1+o(1))/r², as required.

## Physical extremizers at both even residues

Use the signed double of any regular base when r/2 is odd and of any almost regular base when r/2 is even (delete one vertex from a regular cyclic tournament to obtain the latter). Every resulting score deviation is ±1/2. In pair coordinates the all-aligned s lives in the minus space and the minus part of Ds has B1/√2−1/(2√2), with B the original skew matrix, while the plus part is constant. On an almost regular base all entries of B1 are ±1, so ||Ds||=O(√r). The condition holds in both residue classes, giving the actual best leading saddle penalty on all even orders.

Two different tests are needed: near-regularity alone permits the Brualdi–Li family, whereas the transported score read rejects it. This theorem is about exponential factors; it does not choose a unique finite quotient or resolve the comparison of saddle prefactors.
