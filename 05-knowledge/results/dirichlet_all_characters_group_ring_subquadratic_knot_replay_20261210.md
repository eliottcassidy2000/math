# One rational subquadratic replay serves every character of a modulus

The [rational orbit test](dirichlet_galois_orbit_rational_fourth_knot_norm_test_20261210.md) and [subquadratic Möbius replay](riemann_power_gate_subquadratic_mobius_floor_quotient_replay_20261210.md) combine without individual complex character arithmetic. The single state space is the rational group algebra of the unit residues. Its norm preserves every class simultaneously, and the contracted divisor recursion still works.

Fix a modulus \(q\) and gate order \(\ell\ge2\), let \(U=(\mathbb Z/q)^\times\), and use basis symbols \([a]\) with multiplication \([a][b]=[ab]\). Define at \(N=m^{2\ell}\)
\[
\begin{aligned}
L_N&=\sum_{\substack{n\le N\\(n,q)=1}}[n]n^{-\ell},\\
W_N&=\sum_{\substack{d^\ell k\le N\\(d,q)=1}}\mu(d)[d]\,(dk)^{-\ell},\\
V_N&=L_N W_N-H_N^{(\ell)}[1],\qquad H_N^{(\ell)}=\sum_{k\le N}k^{-\ell}.
\end{aligned}
\]
For a character \(\chi\) of \(U\), evaluation \([a]\mapsto\chi(a)\) gives exactly its previously constructed normalized orbit discrepancy. Parseval gives
\[
\sum_{a\in U}|V_N[a]|^2=\frac1{|U|}\sum_{\chi\bmod q}|V_N(\chi)|^2.
\]
Consequently \(O_\epsilon(m^{-4\ell+2+\epsilon})\) on this single nonnegative rational norm is equivalent to simultaneous GRH for every character modulo \(q\) (including RH through the principal character). If only a Galois orbit \(\mathcal O\) is wanted, convolve first with
\[
e_{\mathcal O}=\frac1{|U|}\sum_{a\in U}\Big(\sum_{\chi\in\mathcal O}\overline{\chi(a)}\Big)[a].
\]
The inner sum is a rational integer by Galois invariance and integrality. Fourier evaluation shows that this projects onto precisely the desired orbit. Thus the projection and norm remain rational.

## Grouped arithmetic with a contracting vector inverse

Let
\[
F(x)=\sum_{\substack{d\le x\\(d,q)=1}}\mu(d)[d]d^{-\ell},
\qquad
P(x)=\sum_{\substack{k\le x\\(k,q)=1}}[k]k^{-\ell}.
\]
The exact relation is
\[
F(x)=[1]-\sum_{\substack{2\le k\le x\\(k,q)=1}}
             k^{-\ell}[k]\,F(\lfloor x/k\rfloor).
\]
This is the ordinary divisor cancellation taken in the group ring: the term for \(dk=n\) has basis element \([n]\). Grouping equal floor quotients makes each coefficient a difference of two \(P\) values; multiplication is just convolution on the fixed finite group. In the coefficient \(\ell^1\) norm, \(\|uv\|_1\le\|u\|_1\|v\|_1\), and the exact sum of coefficient norms is at most \(\zeta(\ell)-1<1\). Thus the same stability argument applies to the whole vector. In particular no amplifying cancellation across characters is needed to make the recurrence stable.

For large progression prefixes \(P(x)[a]\), approximate tails by Euler–Maclaurin with step \(q\). If \(r>x\) is the first positive integer in class \(a\), the tail is
\[
\frac{r^{1-\ell}}{q(\ell-1)}+\frac1{2r^\ell}+
                 \frac{\ell q}{12r^{\ell+1}}+O_{q,\ell}(r^{-\ell-3}).
\]
This is the usual tail formula for the smooth sequence \((r+jq)^{-\ell}\); the next retained derivative and integral remainder have the indicated order. The ordinary harmonic prefixes in the outer grouping use the scalar version, i.e. \(q=1\).

Now put \(T=m^2,\ S=\lfloor T^{2\ell/(2\ell+1)}\rfloor\), as in the scalar replay. Explicitly sum low \(d\le S\) for \(W_N\), and group the rest by \(j=\lfloor N/d^\ell\rfloor\). Their weights are \(H_j^{(\ell)}\), and their \(F\)-endpoints are \(\lfloor(N/j)^{1/\ell}\rfloor\). The recursive-state count and grouped arithmetic cost are identical up to constants depending on \(q\): each high argument from an endpoint \(u\) is a floor quotient of \(u\), and a state of size \(x\) costs \(O_q(\sqrt{x})\). The total is
\[
\widetilde O_{q,\ell}\!\left(m^{4\ell/(2\ell+1)}\right).
\]
This includes low sieving, fixed-group convolution, and integer roots, and does not separately read Möbius signs above \(S\).

For precision, use fixed-point scale \(B=T^{\ell+5}\). Progression and scalar prefixes have uniform norm error \(O_{q,\ell}(S/B+S^{-\ell-3})\). The \(O(\sqrt T)\) groups per recursive state multiply this error by at most \(O(\sqrt T)\), and the uniform contraction prevents exponential growth. The \(O(\sqrt T)\) outer boundaries then give final error \(O_{q,\ell}(T^{-\ell})\), just as in the scalar replay. \(L_N=P(N)\) and \(H_N^{(\ell)}\) need only one tail evaluation each. This precision is below the test scale \(m^{-2\ell+1}\) in norm. The bit lengths of fixed-point numerators and of the arguments to the rational corrections are \(O_{q,\ell}(\log m)\) for fixed \(q,\ell\).

Thus one grouped rational calculation gives all residue-class perspectives and their orbit projections at once. It improves the replay, not the analytic bound that would establish GRH.
