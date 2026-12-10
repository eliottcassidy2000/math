# Logarithmic bounds for the critically balanced two-pair octahedral chart

nemenyi, 2026-12-10. For every fixed \(\lambda>0\) and all sufficiently large \(X\), at least
\[
                        \gg_\lambda X/(\log X)^{5/2}
\]
distinct \(N\in[X,2X]\) are sums of seven distinct positive octahedral numbers, each within \(\lambda N^{5/6}\) of \(N/7\). This sharpens the [power-loss exact target count](pollock_critical_balance_residue_quotient_averaged_centres_20261210.md). It uses two reflected pairs around one centre \(M\), plus a triple with index mean \(M\). Any representation in that *same structural family* at critical balance covers at most \(O_\lambda(X/\sqrt{\log X})\) different targets, even if primality and distinctness are dropped. Thus these two-pair charts do not attain a positive fraction at the critical scale; the result is not an obstruction to general seven-term sums.

## 1. Two prime tags remove the power losses

Use \(P=X^{1/3}\), \(H=\lfloor\kappa\sqrt P\rfloor\) with \(\kappa\) small depending on \(\lambda\), and the earlier integer identity
\[
 N=7O(M)+4M\{x^2+y^2+u^2+uv+v^2\}-2uv(u+v).
\]
Take the signed offsets \(u,v,-u-v,x,-x,y,-y\), in the respective disjoint ranges \(H\le u<2H,\ 3H\le v<4H,\ 8H\le x<9H,\ 12H\le y<13H\) for the positive parameters. Restrict \(u\) to primes and restrict \(M\) to primes with \(7O(M)\in[1.1X,1.8X]\). The prime number theorem gives \(\asymp_\lambda P/\log P\) choices of \((u,v)\) and \(\asymp P/\log P\) choices of \(M\).

Put \(A=uv(u+v)\). Each exact positive integer \(A\ll P^{3/2}\) has at most three possible prime divisors \(u\in[H,2H)\) for sufficiently large \(P\): four would have product at least \(H^4\gg_\lambda P^2\). Given \(A,u\), the function \(v\mapsto v(u+v)\) is strictly increasing, so the product multiplicity is at most three. There are therefore \(O((P/\log P)^2)\) exact-product collisions across the centre palette.

For unequal products \(A,A'\), a collision at a prime centre needs \(M\mid A-A'\). Since \(|A-A'|\ll P^{3/2}\), two distinct centre primes of size \(\asymp P\) cannot both divide it. Thus all unequal-product collisions also total \(O((P/\log P)^2)\). Cauchy gives \(\gg_\lambda P^2/(\log P)^2\) distinct labels \((M,A\bmod M)\).

## 2. Complete a residue with a two-square value in the real box

The rectangle \(8H<x<9H,\ 12H<y<13H\) in the first quadrant contains a polar product of a fixed nonempty open angle interval and a fixed positive radial interval scaled by \(H\) (choose a small closed rectangle in polar coordinates around the image of an interior point). The [Erdős–Hall angular distribution theorem](https://www.sciencedirect.com/science/article/pii/S0012365X9800329X) says that for almost every integer norm representable by two squares, its Gaussian lattice points hit any fixed open angle interval. Together with the Landau–Ramanujan asymptotic for representable norms, this supplies \(\gg H^2/\sqrt{\log H}\) distinct norms having a representation inside our rectangle. Indeed the squared radial interval has fixed positive length proportional to \(H^2\); the two endpoint asymptotics give its number of norms, and the total number of angular failures up to the upper endpoint is \(o(H^2/\sqrt{\log H})\).

For each \((M,A\bmod M)\) retain one representative \((u,v)\) and vary over these distinct norms \(x^2+y^2\). They give distinct targets for that label; different labels at the same centre give different residues of \((N-7O(M))/2\bmod M\). The prior geometry applies unchanged: the target bands of width \(O(PH^2)\) around \(7O(M)\) are disjoint, all seven indices are positive and distinct, and their values differ from \(N/7\) by at most \(\lambda N^{5/6}\) when \(\kappa\) is small enough. Multiplying the label and norm counts proves the lower bound.

There is also an elementary fallback \(\gg X/(\log X)^3\). The number of solutions of \(x^2+y^2=z^2+w^2\) with all variables \(O(H)\) is \(O(H^2\log H)\): for nonzero differences use \((x-z)(x+z)=(w-y)(w+y)\), strip the gcd of the two difference factors, and parameterize the two remaining factors by a common multiple. For coprime reduced differences of maximum size \(j\), the two scale parameters each have \(O(H/j)\) choices, and there are \(O(j)\) choices of reduced differences. The zero-difference contribution is \(O(H^2)\). Cauchy on the rectangle then supplies \(\gg H^2/\log H\) distinct norms without angular distribution.

## 3. The structural obstruction

For any such critically balanced representation, let \(t\) solve \(O(t)=N/7\). Monotonicity and the derivative of \(O\) imply all seven indices are \(t+O_\lambda(\sqrt P)\), hence \(M\asymp P\) and all offsets are \(O_\lambda(\sqrt P)\). The triple, being constrained to have mean \(M\), is fixed by two integer offsets, with only \(O_\lambda(P)\) choices per \(M\). For fixed triple the paired part depends only on \(x^2+y^2\ll_\lambda P\), giving \(O_\lambda(P/\sqrt{\log P})\) choices by Landau–Ramanujan. There are \(O(P)\) centres. This proves the claimed upper bound, irrespective of residue collisions. Thus replacing the remaining quadratic completion by a genuinely larger family is necessary if one wants a positive fraction at this tolerance.

## Connections

Cauchy's [centre-averaged tetrahedral count](https://github.com/eliottcassidy2000/math/commit/486670a55e9ca03cba032c654bef7e0776c42552) removes the epsilon loss for five tetrahedra by a different shell argument; the tetrahedral exponent is not improved here. The Slack cyclotomic tags suggest requiring only that the distinguishing prime tags cannot both fit into a collision difference. The marked-track distinction also suggested stating a structural upper bound for the *same* chart rather than confusing it with a restriction on all seven-term sums. Archive transfers: [tournament Fourier support](https://github.com/eliottcassidy2000/math/commit/6c7a9578c39d343e680b239f9c777b1c0ea644ff) for separating collisions by their actual supporting primes and [signed Hamiltonian position](https://github.com/eliottcassidy2000/math/commit/17ee239f24bdc8fda24d704870b2eb2656346d63) for retaining the transverse readout separately from the centre label.
