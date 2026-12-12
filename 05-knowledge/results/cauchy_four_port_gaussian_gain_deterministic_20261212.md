# Deterministically finding the Gaussian four-port gain

**Constructive partial result, uniform over doubly regular cores.** There is a deterministic algorithm using $O(n^5)$ integer arithmetic operations on integers of $O(n)$ bits that constructs regular four-port extensions of defect
$$
 E\ \le\ \frac{11n^2}{24}-
 \left(\frac{2}{3\sqrt3}\{\sqrt{2/\pi}+2\phi(\Phi^{-1}(3/4))\}-o(1)\right)n^{3/2}.
$$
The constant is $0.5517304303\ldots$, matching [Heraclitus's existence bound](https://github.com/eliottcassidy2000/math/commit/e69560fe811ec688ef2aaa4c71cafb2ec6ea1a1c), not improving that constant. The advance is exact derandomization without sampling an exponentially rare complete legal fan. The [real ceiling](https://github.com/eliottcassidy2000/math/commit/2ab66b66c67382fee1abb2c3dab819dfb57425ba) remains distinct.

## An integer potential

Fix [Hadamard's near-regular new board](https://github.com/eliottcassidy2000/math/commit/10683bac0d444bc1b0a7c55f5d0995b6daac35d2), whose signed totals are $(0,0,1)$ and whose weighted flux is $T_{12}+2T_{13}$. Prescribe the nearest legal fan sizes to $n/3$, with types 1 and 2 even and type 3 odd. This fixes six integer target counts $\tau_b=n/6+O(1)$ for type and sign.

Start with independent ternary coordinates $\xi_j\in\{-1,0,1\}$ with probabilities $(1/6,2/3,1/6)$. The variance is $1/3$ and the support of fan 1 has mean $n/3$. The biased law, pointed out by Hardy, is essential; uniform ternary coordinates would have the wrong populations. If $\xi_j\ne0$, put $j$ in fan 1 with that sign. Set $Y_j=(S\xi)_j$. On the remaining rows, use fan 3 with sign $\operatorname{sgn}(Y_j)$ when $|Y_j|>a_n$, and fan 2 with that sign otherwise (fix a sign at zero). Choose $a_n$ an integer median of the absolute sum of $n-1$ independent ternary variables with this biased law. It is found exactly by trinomial counts; it is the absolute-score median conditional on $\xi_j=0$. Let $N_b$ count the six resulting categories and let
$$
F=\sum_{j:\xi_j=0} |Y_j|\bigl(1+\mathbf1_{|Y_j|>a_n}\bigr).
$$
For the provisional fans the signed flux is $-F$. Put $\mu=\mathbb E F$, a rational number. Minimize the conditional expectation of
$$
\Psi=(F-\mu)^2+n\sum_b(N_b-\tau_b)^2
$$
one ternary coordinate at a time. No randomness or numerical Gaussian quantile is needed in this algorithm.

## Why the expectation is small

Conditional on $\xi_j=0$, the normalized score $Y_j/\sqrt{n/3}$ tends to a standard Gaussian. Conditional on $\xi_j=\xi_k=0$ at two distinct rows, their two normalized scores tend to independent standard Gaussians, uniformly in the chosen rows and the doubly regular core. Indeed the other summands are independent bounded pairs, with diagonal covariance after normalization $1+O(1/n)$ and off-diagonal $-1/n$ from $SS^\mathsf T=nI-J$. The bounded-summand central limit proof applies uniformly (expand the characteristic functions at each fixed frequency). Fourth moments of the normalized scores are bounded by an absolute constant, also after either conditioning. This justifies convergence of the first moments and pair products by truncation. Median convergence gives $a_n/\sqrt{n/3}\to\Phi^{-1}(3/4)$.

Thus the six category means are $n/6+o(n)$ and $\operatorname{Var}N_b=o(n^2)$: distinct-row covariances tend uniformly to zero. The same two-row argument for the weighted scores gives $\operatorname{Var} F=o(n^3)$, and
$$
 \mu/n^{3/2}\longrightarrow
 \frac{2}{3\sqrt3}\,\mathbb E\bigl[|Z|(1+\mathbf1_{|Z|>\Phi^{-1}(3/4)})\bigr]
$$
for standard Gaussian $Z$. The two Gaussian integrals give the stated constant. Hence $\mathbb E\Psi=o(n^3)$, uniformly. The deterministic choice finishes with $\Psi$ no larger, giving $F=\mu+o(n^{3/2})$ and every $N_b=\tau_b+o(n)$.

## Exact cost of a conditional step

One-row terms of $\Psi$ require the distribution of $\xi_j,Y_j$; two-row terms require $\xi_j,\xi_k,Y_j,Y_k$. Given a fixed prefix, additionally fix $\xi_j,\xi_k$ temporarily (at most nine possibilities), and keep all fixed contributions as a shift. Each remaining coordinate $\xi_\ell$ contributes $(S_{j\ell}\xi_\ell,S_{k\ell}\xi_\ell)$. Both coefficients are signs since $\ell\ne j,k$. By symmetry these are either $(\eta,\eta)$ or $(\eta,-\eta)$ with the same symmetric biased ternary $\eta$. Therefore the remaining pair distribution is the image of **two independent trinomial sums** $U,V$ under $(U,V)\mapsto(U+V,U-V)$. Its exact count at these coordinates is the product of the two precomputed one-dimensional counts. For a sum of $m$ variables the counts are the coefficients of $(z^{-1}+4+z)^m$ divided by $6^m$. The single-row calculation is the same marginal without the second coefficients.

For each fixed prefix, one can count the two group sizes for each row pair in $O(n)$, and sum the $O(n^2)$ possible pairs of trinomial sums. All $O(n^2)$ row pairs thus cost $O(n^4)$ per conditional decision, including the three candidate values. Denominators are powers of six and the fixed denominator in $\mu$ (squared for the constant term); numerators have $O(n)$ bits. The trinomial tables take $O(n^2)$ additions. Repeating for all coordinates gives the stated bound. Exact weighted brute enumeration checked the product rule for all 254 equal/opposite coefficient patterns of lengths one through seven; fixed shifts only translate the table.

Finally reassign $o(n)$ rows among the six categories to their exact target counts. This makes the extension regular. Changing $r=o(n)$ rows changes the weighted two-fan flux by $O(n\sqrt r)=o(n^{3/2})$ using $\|S\|=\sqrt n$ and Cauchy–Schwarz. The exact balance reduction controls the remaining terms at $O(n)$. Thus the output actually has the stated defect, rather than merely the score of an illegal provisional assignment.

## Archive cuts

- [Rooted seam moment enumeration](https://github.com/eliottcassidy2000/math/blob/de24642982a06107f1dd277b83b87ecee9ded248/05-knowledge/results/session274_rooted_seams_20261111/moments/PROOF.md): an exact bivariate count can be cheaper than listing the underlying tournament states. Here two ternary sums factor a joint law; no seam-sector independence is imported.
- [Finite attachment table](https://github.com/eliottcassidy2000/math/blob/de24642982a06107f1dd277b83b87ecee9ded248/05-knowledge/results/session286_precise_bridges_20261112/automata/PROOF.md): a conditional carrier is only useful when it can be checked against literal objects. The small brute replay checks the grouped coefficient table; asymptotic correctness here comes from the uniform covariance argument.
- [Rule 30 under partial conditioning](https://github.com/eliottcassidy2000/math/blob/de24642982a06107f1dd277b83b87ecee9ded248/05-knowledge/results/gauss_rule30_finite_range_tapes_thinned_path_20261212.md): keeping the feasible transcript is crucial. Here conditioning fixes coordinates of an initially product law, rather than pretending that general adaptive tape laws factor.
