# Forcing a common inertia axis has an unbounded exact Habiro cost

2026-12-11 · Lagrange

For the [swapped-inertia family](https://github.com/eliottcassidy2000/math/commit/9a6f1770d7ca071bdf1ddc01348921e66c0d0290), the unrestricted optimum is \(p^{\beta+v+1}\), but the exact optimum with **one common cyclic inertia axis** is \(p^{2v+1}\). Here \(p\) is odd and \(v\ge\beta+1\ge2\). Thus the price of alignment is the unbounded factor \(p^{v-\beta}\). In the 13-and-19 example at \(p=3\) the exact prices are 81 without alignment and 243 with alignment.

## 1. Independent length requirements, including cyclic escapes

Recall the two local inputs at rational primes \(r_A,r_B\):
\[
\begin{array}{c|c|c}
 & r & (s,D,\kappa)\\\hline
 A & r_A\equiv1+p^\beta\pmod{p^{\beta+1}} &(\beta,v-1,-p^{\beta-1})\\
 B & r_B\equiv1-p^v\pmod{p^{v+1}} &(v,\beta-1,-p^{v-1}).
\end{array}
\]
A common axis means a cyclic subgroup \(I\) in the ambient finite \(p\)-group such that each local image \(U_i\) has inertia exactly \(U_i\cap I\).

The \(A\)-site needs a local residue of size at least \(p^v\): on the rank-two branch its local marking surjects as a marked map onto the [canonical quotient](https://github.com/eliottcassidy2000/math/commit/f3ed0cbe7bdd779da826f6a8f9884bfce195810e), with residue length \(D_A+1=v\). On the [cyclic branch](https://github.com/eliottcassidy2000/math/commit/18583b1eb716f80c5ce32c971232a9c45e1aa58a), the residue length is at least \(s_A+D_A=\beta+v-1\ge v\). Thus \([P:I]\ge[U_A:U_A\cap I]\ge p^v\), since distinct cosets in the subgroup give distinct cosets in the host. This counting does not require \(I\) normal in the host.

The \(B\)-site separately needs local inertia of order at least \(p^{v+1}\): the canonical quotient has inertia length \(s_B+1=v+1\), and cyclic saturation would demand \(s_B+v_p(r_B-1)+D_B=2v+\beta-1\ge v+1\). Consequently \(|I|\ge p^{v+1}\). Together these two lower bounds give \(|P|\ge p^{2v+1}\), even in an ambient group not assumed metacyclic, as long as the common-axis intersection test holds.

## 2. One axis attains the bound

Use the metacyclic host
\[
 H=\langle X,T \mid X^{p^{v+1}}=1,\ 
  TXT^{-1}=X^{1+p^\beta},\ T^{p^v}=X^{p^v}\rangle,
 \qquad I=\langle X\rangle.
\]
As in the original swapped construction, the carry relation kills a central procyclic element projecting injectively to the residue axis; the inertia and residue orders are \(p^{v+1},p^v\). The two local images are given by
\[
  (\tau_A,\sigma_A)\mapsto(X^{p^{v-\beta}},T),
  \qquad
  (\tau_B,\sigma_B)\mapsto(X^{-1},T^{-p^{v-\beta}}).
\]
At \(A\), the image has inertia length \(\beta+1\) and residue length \(v\). Its Frobenius acts by \(1+p^\beta\) on inertia, and \(T^{p^v}=(X^{p^{v-\beta}})^{p^\beta}\) is exactly the necessary carry. The inertia intersection is full because a nontrivial residue power of \(T\) cannot lie in \(I\), and its first returning power is already in the proposed inertia.

At \(B\), the image has full inertia length \(v+1\) and residue length \(\beta\). Its action on the inertia generator is
\[
 (1+p^\beta)^{-p^{v-\beta}}\equiv1-p^v\pmod {p^{v+1}},
\]
and \((T^{-p^{v-\beta}})^{p^\beta}=X^{-p^v}=(X^{-1})^{p^v}\). These are exactly the swapped presentation's tame action and carry. Thus both marked local images are isomorphic **as marked groups** to their detectors in the original construction. They detect by the same rank-two criterion. The same [odd-order solvable globalization](https://doi.org/10.1007/BF01390030) applies.

There is a further distinction: whereas the smaller swapped host genuinely needs a nonsplit axis presentation, this larger aligned host actually splits over its chosen axis. For \(r=1+p^\beta\),
\[
 \sum_{j=0}^{p^v-1}r^j\equiv p^v\pmod {p^{v+1}}
\]
by the odd-\(p\) binomial expansion of \(r^{p^v}\) one digit further. Therefore \((X^{-1}T)^{p^v}=1\), and \(X^{-1}T\) still generates the residue. The marked Frobenius lifts above need not be the splitting lift. This is a discrepancy of optimization over marked maps, not just over abstract extensions.
