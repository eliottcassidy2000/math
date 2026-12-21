# One Boolean corner changes the strict crown's torsion by exactly one

For K>=2 sites and m>=3 colors, let S be the [strict anonymous support matrix](https://github.com/eliottcassidy2000/math/blob/de904afa7b425c00111b46f8d134b2928dc2c5ac/research/hadamard-gilbreath-crown-near-support-one-match-removes-torsion.md). Modify only its m-by-m corner indexed by the monochromatic inventories Ke_i and Ke_j. Add an arbitrary integer matrix W there, zero elsewhere. Put D=mK(K+1)/2−K². Then the modified matrix has mK−1 unit Smith factors and at most one further nonzero factor:

    |D + sum of all W_ij|.

If that integer vanishes, the rational rank is mK−1. Otherwise the rational rank stays mK. For example at K=8,m=3 a single 0→1 monochromatic diagonal edit changes 44 to 45; a single 1→0 monochromatic off-diagonal edit changes 44 to 43. The rank remains 24. The much stronger relaxation of one same-color match in one named color is a different edit: it changes an entire threshold band and replaces every nonunit with 1.

## Proof

Use the same integral marginal image and F_i(s)=sum_{u>K-s}m_i(u) as in the strict support computation. Since a monochromatic row Ke_i is exactly the indicator a_i=K, an added corner W_ij contributes W_ij*m_j(K) to the output at that row. Equivalently replace F_i(K) by F_i(K)−sum_j W_ij*m_j(K), leaving all F_i(s) for s<K unchanged.

An invisible marginal modulo any integer must have these *modified* F_i(s)=lambda*s and v=K*lambda by the unit-move argument. Since K>=2 the value at s=1 was not modified, so m_j(K)=lambda for all j. Write w_i=sum_j W_ij. It follows that m_i(0)=−w_i*lambda and m_i(1)=(1+w_i)*lambda, while m_i(u)=lambda for u>=2. The mass equations still hold, and the moment equation is exactly (D+sum_i w_i)*lambda=0. The integrally saturated marginal map therefore gives the entire kernel count modulo every integer. This proves the Smith law, including a single additional free kernel direction when D+sum W=0.

For K=1 the key s=1 comparison would itself be modified; that case is simply J_m−I_m+W and is excluded.
