# Eight octahedral summands suffice at every height

**PROVED, using the inherited finite certificate.** Every positive integer is a sum of at most eight ordinary positive octahedral numbers \(O(j)=(2j^3+j)/3\). Above \(10^{20}\) the proof gives eight positive indices without any finite search. Together with the finite certificate this improves the repository's [universal bound of nine](../pollock_octahedral_nine_dyadic_20261201/README.md) to eight. The exact universal minimum is now in \(\{7,8\}\); 17 needs seven (only 1 and 6 are available). The argument does not prove Pollock's seven-term conjecture or assert publication priority.

## Inheritance and change of method

The [adaptive equal odd-mean chart](../pollock_adaptive_centers_20261203/README.md) makes the six paired terms a universally soluble ternary triangular fill. Its one unpaired variable can miss altogether: see the [exact one-port fibre count](https://github.com/eliottcassidy2000/math/commit/22a7c60882) and the [disjoint shifts / 23-port repair](https://github.com/eliottcassidy2000/math/commit/ad422b30ea). The [eight-term divisor-shell construction](../pollock_octahedral_eight_divisor_shell_20261203/README.md) requires a divisor near cube-root scale. We instead select a **prime scale that need not divide the target**, and attach two independently placed singleton indices. The source for the two-singleton curve architecture is [Basak–Dong–Saettone–Zaharescu, §9](https://arxiv.org/html/2608.08019v1#S9); our octahedral specialization uses triangular completion, the degenerate conic, and a Fourier-smoothed interval cutoff. The smoothing retains a common modular and real witness rather than replacing it with just the size of a residue image.

## 1. Every prime-scale target has two short singleton indices

Let \(p\ge4\,000\,000\) be prime and let \(A\) be any integer. We find positive \(u,v\le2p/3\) with
\[
 O(u)+O(v)\equiv A\pmod{4p}.
\]
Since \(O(j)\equiv j\pmod4\), take \(u\equiv0\pmod4\) and \(v\equiv A\pmod4\), independently. Modulo \(p\) the problem is \(2(x^3+y^3)+x+y=t\), where \(t=3A\bmod p\).

For \(t\ne0\), the projective plane cubic is geometrically irreducible. If reducible, it has a line over the algebraic closure. A vertical or horizontal line cannot be a factor, nor can the line at infinity. On any other affine line \(y=a x+b\) the cubic coefficient forces \(a^3=-1\); the quadratic coefficient then forces \(b=0\), the linear coefficient forces \(a=-1\), and the constant requires \(t=0\). When \(t=0\) use just the smooth conic \(2(x^2-xy+y^2)+1=0\) in the factorization \((x+y)(2(x^2-xy+y^2)+1)=0\). Using only the line \(x+y=0\) could impose a spurious restriction on the two physical residue classes modulo 4.

Write \(C\) for this selected affine curve. Its smooth projective model has genus at most one and gives
\[
 \#C(\mathbb F_p)\ge p-2\sqrt p-7.
\]
Indeed the cubic and conic each meet infinity transversely at at most three geometric points (top binary forms squarefree for \(p>3\)); the cubic can have at most one singular point over the algebraic closure and at most two branches there. These bounds allow removing all the affected points when passing between models. For each \((a,b)\ne(0,0)\) in \(\mathbb F_p^2\),
\[
 \left|\sum_{(x,y)\in C(\mathbb F_p)} e^{2\pi i(ax+by)/p}\right|\le 10\sqrt p.
\]
For clarity, on the smooth model the function \(ax+by\) is nonconstant because the curve is not a line. Its poles are simple, at no more than three points at infinity: there \(Z\) is a local uniformizer after passing to an affine projective chart. It has at least one pole, so is not of Artin–Schreier form up to an additive constant. The [Bombieri bound for additive sums on curves](https://doi.org/10.2307/2373048) gives \((2g-2+2s)\sqrt p\le6\sqrt p\) with \(s\le3\) the number of geometric poles. Removing points at infinity that are regular for the function, or returning between the normalization and its singular affine model, changes the sum by at most six. This is smaller than the stated slack.

Now put \(H=\lfloor p/12\rfloor\) and set \(W=({\bf1}_{[0,H-1]}*{\bf1}_{[-H+1,0]})/H\) on \(\mathbb F_p\); the convolution is the unnormalized sum. This tent is nonnegative, supported on \([-H+1,H-1]\), has \(W(0)=1\), and has nonnegative Fourier coefficients (autocorrelation). With \(\widehat W(k)=p^{-1}\sum_x W(x)e^{-2\pi ikx/p}\), one has \(\widehat W(0)=H/p\) and \(\sum_k|\widehat W(k)|=1\). Transport a copy by \(i\mapsto r+4(H-1)+4i\) for each desired class representative \(r\in\{1,2,3,4\}\). The physical support is \(r,r+4,\ldots,r+8(H-1)\), wholly in \([1,2p/3]\). Translation and dilation preserve the zero coefficient and the Fourier \(\ell^1\) norm. Hence the two weighted windows have total mass on \(C\) at least
\[
 (H/p)^2(p-2\sqrt p-7)-10\sqrt p
 \;\ge\; (p-2\sqrt p-7)/169-10\sqrt p>0.
\]
Here \(H/p\ge1/13\) and \(\sqrt p\ge2000\). This is a target-by-target bound: no independence over different primes is needed, and smoothing loses no \(\log^2 p\) factor. Distinct physical integers in either window remain distinct mod \(p\), so a weighted point supplies the required \(u,v\).

## 2. Six positive paired terms complete the residual

Take \(N\ge10^{20}\) and \(X=(20N/19)^{1/3}\). By [Dusart, Proposition 5.4](https://doi.org/10.1007/s11139-016-9839-4) there is a prime \(X<p\le(101/100)X\): \(X>4\cdot10^6\) and \(1/\log^3 X<1/100\). As \((19/20)/(101/100)^3>23/25\), this gives
\[
 (23/25)p^3 < N < (19/20)p^3.
\]
Let \(m=(p-1)/2\), \(T_j=j(j+1)/2\), and \(D(p)=O(m)+O(m+1)=(p^3+5p)/6\). The identity
\[
 O(m-j)+O(m+1+j)=D(p)+4pT_j
\]
holds exactly. Put \(B=3D(p)\) and choose \(u,v\) from the first part with \(A=N-B\). Since \(O(u)+O(v)\le (32/81)p^3+(4/9)p\), the integer
\[
 R=\frac{N-B-O(u)-O(v)}{4p}
\]
satisfies \(0<R<(9/80)p^2<(p^2-1)/8=T_m\). For the lower inequality use \(23/25-1/2-32/81>0\), whose cubic margin exceeds \((5/2+4/9)p\) at the stated prime threshold. The upper bound uses \(N<(19/20)p^3\) and \(B>p^3/2\). Gauss's three-triangular theorem (or apply Legendre to \(8R+3\), whose three square roots must all be odd) gives \(R=T_{j_1}+T_{j_2}+T_{j_3}\) with all \(0\le j_i<m\). The latter inequality guarantees positivity of all six pair indices. Append \(u,v\) to obtain eight.

For \(N<10^{20}\), the [inherited finite certificate](https://github.com/eliottcassidy2000/math/commit/22a7c60882) already gives at most seven, with room to spare. No logarithmic-height or CF-graph bound is required to establish the universal eight.

### Exact non-asymptotic witness and frontier

At \(N=10^{20}\), take \(p=4721653\), ports \(16,415157\), and triangular indices \(2,70407,2237409\). The eight octahedral indices are
\[
 (2360824,2360829,2290419,2431234,123417,4598236,16,415157).
\]
Their \(O\)-values add to \(10^{20}\) exactly. The example was obtained by scanning the port value tables in the two modulo-4 classes and a two-pointer triangular fill, not by using Fourier counts as an algorithm.

The singleton version would require a short root of a cubic for a movable \(p\), replacing a positive-dimensional curve by a zero-dimensional fibre. The argument here gives no such statement: indeed nonempty two-port boxes can coexist with empty one-port fibres for the same prime. This is the precise step where lowering the budget from eight to seven needs another argument.
