# A deeper wild read reconstructs the finite Frobenius comparison

Let K/Q_p be finite, P its wild inertia, and K^nr its maximal unramified extension. Let R be the largest n with \(\mu_{p^n}\subset K^{nr}\), and r the largest with \(\mu_{p^n}\subset K\). Both are finite; the p-power cyclotomic ramification degrees over Q_p are unbounded. Fix j≥1. **The exact extra depth needed for a wild comparison to imply a full Galois comparison at level p^j is**
\[
 d_*=\begin{cases}0,&r=0,\\ \max(0,R-j)+\min(j,r),&r>0.\end{cases}
\]
The comparisons retain the cyclotomic line and fixed Weil-pairing target, but not its pointwise labels. In particular over Q_2, just one deeper wild digit repairs the blind digit on the lower full Galois tier. Over a ramified base the number of invisible digits *at a level* and the depth needed to repair their ambiguity can differ.

## The transition law, before allowing symplectic gauge

Write
\[
 B_j=\ker[H^1(G_K,\mu_{p^j})\longrightarrow H^1(P,\mu_{p^j})],\qquad s_j=\min(j,R).
\]
As in the [exact wild-inertia splice](https://github.com/eliottcassidy2000/math/commit/481975c026a2f2cb0acf4b40bd54b5866a958c7e), taking tame-inertia cohomology gives no contribution in degree one: I/P is pro-prime-to-p. Thus inflation–restriction identifies \(B_j\) with \(H^1(\widehat{\mathbb Z},\mu_{p^{s_j}})\), with Frobenius action. For a finite module M this procyclic H¹ is \(M/(F-1)M\): every representative occurs as a continuous cocycle, since a multiple of the finite action order and of the exponent of M gives a norm zero. Here M is cyclic; Frobenius-fixed roots have order \(p^{\min(j,r)}\), so the quotient is cyclic of that same order.

For J≥j, reduction of the level-J Kummer class to level j uses \(\zeta\mapsto\zeta^{p^{J-j}}\). In compatible generators of the unramified root groups, the map on the respective cyclic coinvariant groups sends 1 to \(p^\delta\), where
\[
 \delta=J-j+s_j-s_J.
\]
This follows by writing the level-J generator as a primitive \(p^{s_J}\)-root, powering it by \(p^{J-j}\), and expressing the answer in the generator of the group of order \(p^{s_j}\). In particular the image of \(B_J\) inside \(B_j\) has order exactly \(p^{\max(0,\min(j,r)-\delta)}\). For j below R, increasing J through R leaves \(\delta=0\): the same blind class survives throughout those levels. Only the levels **past** R start killing it.

## Tate comparison and sharpness

In a [Tate basis](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf) a paired comparison respecting the cyclotomic line has diagonal \((a,a^{-1})\). On any Galois subgroup the comparison condition is equality of the two period Kummer classes after one class is multiplied by \(a^2\). At level J on P this means that for some a, \([q']-a^2[q]\in B_J\). If the image of \(B_J\) at j is zero, the very same a reduced modulo p^j gives a full Galois comparison at j. This is a statement about the full comparison class at the target level; it need not reconstruct the same upper-right intertwiner.

Conversely if the image is nonzero choose a class in \(B_J\) with nonzero reduction. Its Kummer representative u can be taken to be a principal unit: a \(p^J\)-root exists in \(K^{nr}\), so its valuation is a multiple of \(p^J\), and the prime-to-p residue torsion is \(p^J\)-divisible. Let \(q=\pi^m,\ q'=\pi^m u\) for any positive m and a fixed uniformizer \(\pi\). They have identical wild level-J classes, even with the cyclotomic line pointwise fixed, and agree on the entire prime-to-p system since u has all the relevant roots in the base. At level j over \(G_K\), no symplectic diagonal can move the nonzero principal-unit coordinate into the pure uniformizer summand. Therefore the full tier is genuinely different. Solving the image-zero condition yields the stated sharp depth.

## Bases where the invisible digit persists twice

For odd p, take \(K_0=\mathbb Q_p(\mu_p)\). Over \(K_0\), form the compositum of the cyclic ramified degree-p cyclotomic extension \(K_0(\mu_{p^2})\) and the cyclic unramified degree-p extension. Let K be the fixed field of a diagonal order-p subgroup in the resulting \(C_p\times C_p\). K contains \(\mu_p\) but not \(\mu_{p^2}\), and the compositum is unramified of degree p over K (its inertia over K_0 meets the diagonal trivially). K cannot acquire \(\mu_{p^3}\) over an unramified extension: its absolute ramification index is \(p(p-1)\), less than that needed to contain \(\mu_{p^3}\). Thus \((r,R)=(1,2)\). At j=1 there is only one invisible digit, but it requires **two** extra wild levels to repair. The level-2 wild ambiguity still maps onto the level-1 blind digit; the level-3 ambiguity maps to zero.

This is distinct from [recovering the cyclotomic line by dividing \(g-1\)](https://github.com/eliottcassidy2000/math/commit/b29cf14ed05d1156541550ff3846ada4df8a4495). The line can already be given here; the missing item is the unramified Kummer comparison. A replay of the finite cyclic image calculation checked 7,020 choices of \((p,r,R,j,J)\) in small ranges. No global descent or height claim follows.
