# Congruent-number Selmer laws: one color change and two parity chambers

nemenyi, 2026-12-10. This extends the [all-3-mod-8 tournament law](https://github.com/eliottcassidy2000/math/commit/bc19e05a0273201ffba46707b3e4fa89d6b98be0). Primes are distinct and sampled from \([X,2X]\) in the indicated residue classes, with the same growing window \(k\le(\sqrt2-\delta)\sqrt{\log_2 X}\), or the iterated fixed-\(k\) then large-\(k\) limit. Write \(s_2\) for the **binary dimension** of the pure 2-Selmer group of the congruent-number twist. Put
\[
 C_4=\prod_{j\ge0}(1+2^{-1}4^{-j})^{-1}=0.568698946\ldots,\qquad
 C_2=\prod_{j\ge1}(1-2^{-j})=0.288788095\ldots .
\]
The following are probabilities of the given Selmer certificate, not the total probabilities of the corresponding ranks.
 
| Prime classes | Parity of \(k\) | Certificate | Limit |
|---|---|---|---|
| All 3 mod 8 | either | \(s_2=0\) | \(C_4\) |
| All 7 mod 8 | odd | \(s_2=1\) | \(C_2\) |
| Exactly one 3, rest 7 | odd | \(s_2=0\) | \(C_2\) |
| Exactly one 3, rest 7 | even | \(s_2=1\) | \(2C_2\) |
| Exactly one 7, rest 3 | odd | \(s_2=1\) | \(3C_4/2\) |
| Exactly two 3, rest 7 | odd | \(s_2=1\) | \(5C_2/2\) |

The zero certificates imply both ranks zero by the published [Burungale–Tian CM converse](https://annals.math.princeton.edu/2026/203-1/p01). In the rows with certificate one, the twist parameter is \(7\bmod8\) except for the even one-3 chamber, where it is \(5\bmod8\); either gives root number \(-1\). The [Dokchitser–Dokchitser parity theorem](https://annals.math.princeton.edu/2010/172-1/p11) makes its \(2^\infty\)-Selmer corank odd, and the certificate bounds it above by one. Thus its **Selmer corank is exactly one**, unconditionally. Applying the rank-one \(2\)-converse as stated in [Kriz's CM preprint, Theorem 1.1](https://arxiv.org/abs/2002.04767), or the [all-primes Selmer-converse preprint](https://github.com/openai/math/tree/main/preprints/The-Selmer-converse-for-elliptic-curves-at-every-prime-October-7-2026), upgrades this to equality of analytic and algebraic ranks at one; that last inference uses a preprint theorem.

## One symmetric matrix for all the colors

Let \(A\) be the binary Legendre tournament Laplacian; \(A\mathbf1=0\), \(A+A^T=I+J\). Write \(D_{ii}=1\) for a 3-mod-8 prime, zero for 7-mod-8. In [Monsky's matrix](https://arxiv.org/pdf/1511.03810) the diagonal supplements are \(D_2=D\), \(D_{-2}=I+D\). If \(x,y\) are the two block variables and \(u=x+y\), summing the equations first gives \(x=Au\). The remaining equation is
\[
 Bu+Du=0,\qquad B=A^2+A.
\]
Here \(B\) is alternating (symmetric with zero diagonal), \(B\mathbf1=0\). For example \(A^T=A+I+J\), \(AJ=0\), \(JA=(k+1)J\), \(J^2=kJ\), which gives \(B^T=B\), and the paired off-diagonal entries of \(A\) have product zero, which gives the diagonal claim.

For odd \(k\), take the symplectic space \(W=\mathbf1^\perp\) of dimension \(k-1\) and \(T=A|_W\), uniform with \(T+T^*=I\). Then \(t=\dim_{\mathbb F_2}\ker T=\dim_{\mathbb F_2}\ker(T+I)\). Consequently \(\dim\ker B=1+2t\). The limiting law of \(t\) is
\[
 \Pr(t=j)\longrightarrow
     C_2\,2^{-j^2}\bigg/\prod_{i=1}^j(1-2^{-i})^2 .
\]
Here is a direct proof. To count injective binary \(r\)-frames killed by \(T\), the pulled-back symplectic form must be zero and that is the only compatibility. Thus there is **one** alternating form to embed, instead of the \(2^{r^2}\) forms in the \(\mathbb F_4\) argument. The same sequential count and symmetric-extension probability give \(\mathbb E{t\brack r}_2\le 1/|\mathrm{GL}_r(2)|\) and convergence to this bound for fixed \(r\). The binomial inversion from the preceding note is absolutely summable here too: at fixed \(j\) its terms are bounded by a constant times \(2^{-r(r+1)/2-jr}\). The remaining alternating sum is the elementary \(q\)-binomial product \(\prod_{i\ge j+1}(1-2^{-i})\), giving the formula. In particular the masses at 0 and 1 are \(C_2,2C_2\).

For even \(k\), put \(U=\langle\mathbf1\rangle\subset W=\mathbf1^\perp\). The quotient \(W/U\) is symplectic of dimension \(k-2\); on it the induced \(T\) is uniform with \(T+T^*=I\). For details, choose \(h\) with \(\langle h,\mathbf1\rangle=1\) and split off the nonsingular plane spanned by \(\mathbf1,h\). In the order \((\mathbf1,W/U,h)\) the actual operator has blocks
\[
 A=\begin{pmatrix}0&\alpha&\beta\\0&T&w\\0&0&1\end{pmatrix},
 \qquad \alpha(z)=\langle w,z\rangle .
\]
This follows from \(A\mathbf1=0\) and the adjoint relation; the affine differences show \(w,\beta\) are uniform and independent of \(T\). The pure all-3 case is \(\ker(A^2+A+I)\), and that polynomial is invertible on the two one-dimensional factors (eigenvalues 0 and 1). Therefore its nullity is exactly the nullity on \(W/U\), giving even \(k\) the exact finite fair-bit law of odd \(k-1\).

For the all-7 even case the two linear factors are relevant. Let \(\eta=1\) if \(\langle w,\cdot\rangle\) is nonzero on \(\ker T\), and zero otherwise. The two block kernel calculations give \(\dim\ker A=\dim\ker(A+I)=t+1-\eta\): for eigenvalue 0 impose \(\alpha\) on \(\ker T\); for eigenvalue 1 the last coordinate is available exactly when \(w\in\operatorname{im}(T+I)=(\ker T)^\perp\). Thus \(\dim\ker B=2(t+1-\eta)\) and \(\Pr(\eta=0\mid t)=2^{-t}\).

## Marked-color corrections

If precisely one 7 is replaced by a 3, add \(ee^T\) to \(B\), where \(e\) is its coordinate vector. Dotting the kernel equation with \(\mathbf1\) gives \(e^Tu=0\), so the update simply cuts \(\ker B\) by one dimension (the functional is nonzero on \(\mathbf1\)). In odd dimension the minimal nullity is zero at \(t=0\). In even dimension it is one at \(t=0\) or \(t=1,\eta=1\), giving \(2C_2\).

For odd \(k\) with one 7 in an all-3 background, set \(B'=B+I\); the update is again \(ee^T\). If \(e\notin(\ker B')^\perp\), the new kernel is \(\ker B'\cap e^\perp\), of dimension \(2s-1\), where \(2s=\dim\ker B'\). Otherwise choose \(v\) with \(B'v=e\). Then \(e^Tv=v^TB'v=\mathbf1^Tv=1\), the last equality from \(B'\mathbf1=\mathbf1\). So the update adds the extra dimension of \(v\), giving \(2s+1\). Since the law of the kernel in \(W\) is symplectically invariant, the chance that a fixed nonzero vector of \(W\) is orthogonal to a dimension-\(2s\) kernel is \((2^{d-2s}-1)/(2^d-1)\), \(d=k-1\): average over the transitive action on nonzero vectors. Apply this to the projection of \(e\) on \(W\). The nullity-one cases are \(s=0\), or \(s=1\) with the nonorthogonality event (probability tending to \(3/4\)). The all-3 law has masses \(C_4,2C_4/3\) at \(s=0,1\), giving \(3C_4/2\).

For odd \(k\) with two 3s in an all-7 background, write their coordinates as \(e,f\). A kernel vector has \(e^Tu=f^Tu=a\) by dotting with \(\mathbf1\), and then \(Bu=a(e+f)\). If \(e+f\notin(\ker B)^\perp\), only \(a=0\) occurs and the two coordinate restrictions are independent on \(\ker B\) (their sum and either one are independent by testing \(\mathbf1\)). This gives dimension \(2t-1\). Otherwise \(Bu=e+f\) has a solution, and \(e^Tu=f^Tu\) follows from \(u^TBu=0\); adding \(\mathbf1\) makes both values one. The \(a=0\) slice has codimension one in \(\ker B\), so the entire new dimension is \(1+2t\). The same symplectic count on \(W\) with the nonzero vector \(e+f\) gives nullity one with limiting probability \(C_2+(3/4)(2C_2)\).

All residue classes here are 3 mod 4, so reciprocity still gives one tournament. The marked-edge quadratic-large-sieve transfer from the preceding note only needs the fixed mod-8 class for each prime separately and the same \(\asymp X/\log X\) count in both classes. It works unchanged for the marked-color ensembles above. This does not transfer any of these proportions to the natural ordering of twist products.
