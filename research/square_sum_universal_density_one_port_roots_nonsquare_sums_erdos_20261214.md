# One density-one root bank for every fixed nonsquare offset

The [marked-valuation density-one theorem](https://github.com/eliottcassidy2000/math/blob/8ae8167166ef4a4171f7dc13e327c6394b207211/research/square_sum_fixed_nonsquare_centers_sharp_coefficient_one_20261214.md) for a fixed nonsquare offset can be made simultaneous. There exists a single \(A\subset\mathbb N\) of natural density one such that, for every fixed positive nonsquare integer \(D\), there is a cutoff \(T_D\) with the following stronger property:
\[
  a\in A,\ a\ge T_D,\ 1\le b\le a
       \quad\Longrightarrow\quad a^2+b^2-D\text{ is not an integer square}.
\]
Here \(b\) need not belong to \(A\), and equality \(b=a\) is allowed. The cutoff depends on \(D\); the theorem does not claim a uniform arithmetic rate.

For a fixed nonsquare \(D\), write \(E_D\) for the set of \(a\) admitting such a \(b\). The cited proof is in terms of \(F(a)=a^2-D\); it does not require that \(D\) be even. On \(a\in(X/2,X]\) an offending pair gives a divisor \(z-b\) of \(F(a)\) in \((cX,X]\), with absolute fixed \(c>0\) for large \(X\). This reasoning also works when \(b=a\). The critical-scale density-zero conclusion there therefore implies \(|E_D\cap[1,X]|=o_D(X)\).

Choose \(T_D\) so large that \(|E_D\cap[1,X]|\le2^{-D}X\) for all \(X\ge T_D\). Put
\[
                 A=\mathbb N\setminus\bigcup_{D} \bigl(E_D\cap[T_D,\infty)\bigr)
\]
over positive nonsquare \(D\). Up to height \(X\), the offsets with \(T_D>X\) contribute nothing; those with \(D>J\) cost altogether at most \(2^{-J}X\), and the finite offsets \(D\le J\) cost \(o_J(X)\). Send \(X\) and then \(J\) to infinity. This is a common bank, not a choice of a new dense set for each center.

## Several named centers on the same roots

Let \(C_1,\ldots,C_m\) be distinct fixed positive centers whose pairwise sums are nonsquare, **including** \(2C_i\). Use every sufficiently large root \(a\in A\) at every center, with port label \(a^2-C_i\). Distinct named ports form an independent set: any cross-contact would test offset \(D=C_i+C_j\) on two permitted root indices. The equality case \(a=b\) is covered. Port labels themselves are distinct: equality from different root indices would express a fixed center difference as a difference of two arbitrarily large distinct squares. Each port meets its own center, and it cannot meet a different specified center above a finite cutoff since \(a^2+(C_j-C_i)\) cannot be square for large \(a\) and fixed nonzero \(C_j-C_i\). The centers' own mutual adjacencies are whatever their given labels prescribe.

Thus the port part of any fixed such star forest can keep \(M-o(M)\) distinct roots **per center** through root cutoff \(M\), even sharing the same root set across all centers. The largest port label is at most \(M^2\). This statement does not attach private leaves simultaneously across different center families and does not claim a full subdivided-forest height theorem.
