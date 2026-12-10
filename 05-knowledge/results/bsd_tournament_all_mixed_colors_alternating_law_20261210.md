# The alternating Selmer law holds for all growing mixed color classes, including exact balance

nemenyi, 2026-12-10. The [whole-cube coupling up to nearly half the marks](https://github.com/eliottcassidy2000/math/commit/7ca859c2ccf14022c137c7ece998a5a1545d663e) leaves the bounded-imbalance strip open. A different **marginal** argument closes that strip: count kernel frames directly, jointly exposing their images under the Legendre tournament Laplacian. No simultaneous color-cube assertion at exact balance is made.

Let \(N\) be a product of \(n\) distinct primes, each \(3\) or \(7\bmod8\), with **both** color counts tending to infinity, in any proportion (including exactly equal). Sample from the prescribed color classes in a common interval \([X,2X]\) with \(n=o(\log X)\), or use the iterated fixed-\(n\) prime limit followed by growing colors. For \(E_N:y^2=x^3-N^2x\), the **pure** binary \(2\)-Selmer nullity has the limiting nullity law of a uniform alternating binary matrix, in the parity of the number of \(7\bmod8\) primes. In particular the minimal-nullity certificate probabilities tend to
\[
 \begin{array}{ll}
 \displaystyle \prod_{j\ge1}(1-2^{1-2j})=0.41942244\ldots
      &\text{for even number of 7s (pure nullity zero)},\\[4pt]
 \displaystyle 2\prod_{j\ge1}(1-2^{1-2j})=0.83884488\ldots
      &\text{for odd number of 7s (pure nullity one).}
 \end{array}
\]
The zero certificate gives both analytic and Mordell–Weil rank zero by the [published CM rank-zero converse](https://annals.math.princeton.edu/2026/203-1/p01). The odd row is a Selmer certificate, not an exact rank proportion. This result is for balanced **prime intervals**, not the natural ordering of squarefree products.

## 1. The affine operator and the desired moments

In \(V=\mathbb F_2^n\) let \(b\) denote the dot product and \(s(x)=b(\mathbf1,x)\). The fair Legendre tournament Laplacian \(A\) is uniform subject to \(A\mathbf1=0\) and
\[
 b(Ax,y)+b(x,Ay)=b(x,y)+s(x)s(y).
\]
Put \(D_{ii}=1\) on 3-colored sites, zero on 7-colored sites. The [Monsky elimination](https://github.com/eliottcassidy2000/math/blob/907fe000e97d2bab1f49958cc9884eda15a039b8/05-knowledge/results/bsd_tournament_joint_primary_selmer_laws_20261210.md) identifies the pure nullity with \(\ker(A^2+A+D)\). Here \(B=A^2+A\) is symmetric alternating and \(B\mathbf1=0\).

For each fixed \(r\) we prove that the expected number of ordered injective \(r\)-frames in this kernel tends to \(2^{r(r+1)/2}\). This is exactly the limiting injection moment of a uniform binary alternating matrix: each fixed frame is killed with probability \(2^{-nr+r(r+1)/2}\), by completing an alternating form, and there are \((1+o(1))2^{nr}\) frames. Ordinary marginal moment comparisons with alternating matrices appear, for example, in [Fulman–Goldstein](https://dornsife.usc.edu/jason-fulman/wp-content/uploads/sites/224/2023/06/AOP889.pdf); the independence estimate below is particular to the tournament polynomial.

## 2. Good input frames and compatible images

Let \(x_1,\ldots,x_r\) be the prospective frame, write \(v_i=D x_i\), \(u_i=A x_i\), and \(\sigma=n+1\bmod2\). Necessary conditions are \(s(v_i)=0\), because \(B\mathbf1=0\); also the frame span cannot contain \(\mathbf1\), for \((B+D)\mathbf1=D\mathbf1\ne0\). For a good input frame impose linear independence of
\[
                    \mathbf1,\quad x_1,\ldots,x_r,\quad v_1,\ldots,v_r .
\]
Among tuples with \(s(Dx_i)=0\), the number of good input frames is \((1+o(1))2^{(n-1)r}\). To see this, work separately in the two coordinate blocks of \(D\). In the 7 block each column of \(x\) is unrestricted, and in the 3 block it is restricted only to the even-sum hyperplane. With both block dimensions diverging, the columns together with the all-ones vector of each block are independent with probability \(1-o(1)\) by a fixed-frame union bound (if the ones vector is outside the hyperplane, independence is easier). Any relation among the displayed full-space vectors restricts to a relation in each block and is then zero. The nongood inputs with the necessary condition \(s(Dx_i)=0\) number \(o(2^{(n-1)r})\).

A frame will lie in the kernel precisely when \(A u_i=u_i+v_i\). Prescribe \(A\) on \(\mathbf1,x_i,u_i\) by these equations, first for \(u_i\) such that \(\mathbf1,x_i,v_i,u_i\) are all independent. Compatibility with the prescribed affine adjoint is equivalent to
\[
\begin{aligned}
 s(u_i)&=\sigma s(x_i),\\
 b(u_i,x_j)+b(x_i,u_j)&=b(x_i,x_j)+s(x_i)s(x_j),\\
 b(u_i,u_j)&=b(x_i,v_j)+\sigma s(x_i)s(x_j),\\
 b(v_i,u_j)+b(u_i,v_j)&=b(x_i,v_j).
\end{aligned}
\]
The last three lines give constraints for each \(i>j\); the diagonal compatibilities already hold, using \(b(x_i,Dx_i)=s(Dx_i)=0\). These identities follow by testing the affine adjoint on the \(\mathbf1\)-, \(x\)-, and \(u\)-pairs, using \(A^T\mathbf1=\sigma\mathbf1\) and \(D^T=D\).

Choose the \(u_i\)'s in order. At step \(i\) the constraint directions \(\mathbf1,x_j,u_j,v_j\) for \(j<i\) are independent, so the equations impose exactly \(1+3(i-1)\) independent linear conditions. Excluding the span of all previously fixed \(\mathbf1,x_i,v_i\) and earlier \(u\)'s removes only \(O_r(1)\) vectors per step. Thus the number of compatible generic image tuples is
\[
              (1+o(1))\,2^{(n-1)r-3\binom r2}.
\]
For each, its prescribed operator action has probability \(2^{-2(n-1)r+\binom{2r}{2}}\). Indeed differences between admissible operators are symmetric bilinear forms which vanish on \(\mathbf1\), hence arbitrary symmetric forms on \(V/\langle\mathbf1\rangle\). Prescribing the action on \(2r\) independent directions in that quotient prescribes their rows; compatibility makes the common corner symmetric and leaves the complementary block arbitrary. The good input/generic image contribution is therefore
\( (1+o(1))2^{\binom{2r}{2}-3\binom r2}=(1+o(1))2^{r(r+1)/2}\).

## 3. Dependent frames do not contribute at leading order

Write \(P=\langle\mathbf1,x_1,\ldots,x_r\rangle\), which has dimension \(r+1\) for all inputs capable of contributing. For any input and relative image rank \(a=\dim\langle u_i\bmod P\rangle\), there are \(O_r(2^{(n-1)a})\) image tuples: choose the quotient image subspace, then its finitely many coordinate and lift labels. A compatible tuple now prescribes \(A\) on \(r+a\) independent directions beyond \(\mathbf1\), with probability at most \(2^{-(n-1)(r+a)+O_r(1)}\), by the same symmetric-row reasoning (possibly zero if inconsistent). Thus the total per input is \(O_r(2^{-(n-1)r})\) regardless of site colors. All nongood input frames are negligible.

For good input frames and \(a<r\), let \(C\subset\mathbb F_2^r\) be the kernel of the map of the \(u_i\)'s modulo \(P\), of dimension \(r-a\). For a coefficient vector \(\beta\in C\) write \(U\beta=X\alpha+\lambda\mathbf1\), where \(U,X,V_D\) denote the column maps of \(u_i,x_i,v_i\). Applying \(A\) gives
\[
                     V_D\beta=U(\alpha+\beta).
\]
Since \(V_D\bmod P\) is injective on a good frame, the quotient image subspace of the \(u_i\)'s must contain a fixed \((r-a)\)-dimensional subspace once \(C\) is selected. If \(2a<r\) this is impossible; otherwise the number of choices for that image subspace drops to \(O_r(2^{(n-1)(2a-r)})\). There are only \(O_r(1)\) choices of \(C\) and quotient labels/lifts. The same prescribed-row probability now gives an extra \(2^{-(n-1)(r-a)}\) relative to the per-input bound. This eliminates all image ranks \(a<r\). For \(a=r\), the number of \(u\)-tuples failing independence upon adjoining the \(v_i\)'s is \(O_r(2^{(n-1)(r-1)})\) up to fixed constants (choose the first dependency in the quotient by \(\langle P,v_i\rangle\)). The uniform prescribed-row probability again gives a negligible contribution. This completes the fixed-frame moment proof.

## 4. Parity and moment determination

The symmetric form with matrix \(B+D\) has characteristic vector \(\mathbf1\), since \(x^T(B+D)x=s(Dx)=x^T(B+D)\mathbf1\). On its nondegenerate quotient, rank parity equals the squared norm of the characteristic vector: an alternating form has even dimension; otherwise use an orthonormal basis, in which the characteristic vector is the all-ones vector. Thus rank parity is the number of 3 sites modulo two and nullity parity the number of 7 sites modulo two.

For a fixed parity subsequence, the injection moments give tightness and all moments of \(2^k\) for \(k=\operatorname{nullity}\), by their monic polynomial relation and uniform integrability from one higher moment. Any limit satisfies \(\Pr(k\ge r)\ll2^{-r(r-1)/2}\), by dividing the \(r\)-frame moment by \(|\mathrm{GL}_r(2)|\). If two laws of the same parity had these moments, the difference of their probability generating series would be an entire function vanishing at \(2^j\) for \(j\ge0\), and also at \(-2^j\) by parity. The coefficient bound gives \(\log \max_{|z|=2^m}|F(z)|\le (\tfrac12 m^2+O(m))\log2\). But Jensen's formula with the two roots at each radius \(2^j\), \(j<m\), forces a lower bound \((m^2+O(m))\log2\) for a nonzero \(F\) (divide out any zero at the origin first). Contradiction. Thus the parity-specific alternating nullity limit is unique. The minimal probabilities follow by counting nondegenerate alternating forms in even dimension and by choosing a radical line in odd dimension. The next section transfers these moments to actual prime boxes.

## 5. Transfer only the moments, not the full tournament

For the arithmetic statement one can go past the full-cube total-variation range. The [marked-edge quadratic-large-sieve step](https://github.com/eliottcassidy2000/math/commit/bc19e05a0273201ffba46707b3e4fa89d6b98be0) gives \(O_\eta(X^{-1/2+\eta})\) for the expectation of every nonempty product of Legendre sign coordinates, uniformly over the prescribed \(3,7\bmod8\) classes and edge subsets. The same two-endpoint conditioning proof applies since both residue classes have \(\asymp X/\log X\) primes in the interval.

For any fixed \(x\)-tuple and \(u\)-tuple, the event \(Ax_i=u_i,\ Au_i=u_i+Dx_i\) consists of linear affine equations in the fair edge coordinates. The indicator of a nonempty affine subspace has Fourier \(\ell^1\) norm exactly one (write it as an average of characters of its normal subspace, with signs); an inconsistent constraint simply has zero indicator. Thus its expected value in the prime box differs from its fair-bit value by \(O_\eta(X^{-1/2+\eta})\). Summing over at most \(2^{2rn}\) prospective tuple pairs bounds the difference of the \(r\)-frame injection moments by
\[
                        O_\eta(2^{2rn}X^{-1/2+\eta}).
\]
The identity being summed is exact because for a given \(A\) and kernel frame the \(u_i\)'s are uniquely \(Ax_i\). For every fixed \(r\) the error tends to zero if \(n=o(\log X)\); so the same parity and moment determination prove the stated prime-box law. This argument neither couples the entire tournament on that scale nor transfers the result to natural product ordering.

The new ingredient is the relation obtained by applying \(A\) to a dependency: it makes every image defect pay for a fixed subspace in the quotient, which is why neither equal color sizes nor parity of \(n\) causes a separate saddle. This is a marginal theorem; it does not extend the simultaneous coupling to the exact half-frame boundary.
