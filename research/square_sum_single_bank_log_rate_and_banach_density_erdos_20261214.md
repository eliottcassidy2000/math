# One square-sum bank with an every-cutoff rate and arbitrarily long runs

Fix a positive center \(C\) with \(D=2C\) nonsquare, and an eventually periodic independent root bank of density \(\beta\). There is a **single** infinite independent root bank \(A\) such that
\[
 |A\cap[1,M]|\ \ge\ \frac{1+\beta}{2}M-O_{C,B}\!\left(\frac{M}{\sqrt{\log M}}\right)
\]
at every sufficiently large cutoff. The same \(A\) can contain arbitrarily long intervals of consecutive roots, so it simultaneously has upper Banach density 1. For center 23 the lower natural density is at least \(9573/10780\). We do not claim control of leaf heights for a growing induced star, or optimality of the natural-density bound.

This combines and sharpens the [single-bank lower-density construction](https://github.com/eliottcassidy2000/math/blob/ed4d23ae4e8c1d683aa69d3d38e25cf15b6d5ab5/research/square_sum_single_infinite_positive_lower_density_bank_20261214.md) and the [consecutive-root-window theorem](https://github.com/eliottcassidy2000/math/blob/2e646cc5d98234cecb84e2a249c2bc24a1c3a902/research/ramanujan_square_sum_consecutive_root_windows_and_infinite_limsup_20261214.md). The improvement in the error uses the ratio bound on each deleted edge, not the whole thin-prefix rectangle.

## The ratio-sensitive deletion bound

Let \(\lambda(t)=4+\sqrt{\log(2t)}\). Outside the given periodic bank \(B\), mark roots \(t\) for which \(t^2>D\) and \(P^+(t^2-D)>t\lambda(t)\). Any neighbor \(b\) of a marked root satisfies \(b>t\lambda(t)/3\): apply the [finite isolation factor test](https://github.com/eliottcassidy2000/math/blob/b5588740e318d61f5b618c6a2c9fdd221868c20f/research/square_sum_fixed_center_large_prime_isolated_ports_20261214.md) to the cutoff \(\max(t,b)\). In particular marked roots cannot meet each other. Let \(G\) be the set of marks.

For each omitted progression modulo the fixed period of \(B\), the Chebyshev log calculation through \(M\), with prime cutoff \(M\lambda(M)\), marks at least half its roots minus \(O_{C,B}(M/\sqrt{\log M})\). Indeed its total log mass is \(2(M/q)\log M+O_{C,q}(M)\) in a class of period \(q\). The prime-power CRT errors cost at most \(O(\log M\cdot\pi(M\lambda(M)))=O(M\lambda(M))\). The main small-prime term is \((M/q)\log M+O_{C,q}(M\log\lambda(M))\), by the same quadratic-character prime sum and bad-prime bound. Divide the residual log mass by \(2\log M\). A prime above \(M\lambda(M)\) automatically gives the \(t\)-dependent mark.

To bound deletions, discard a bounded number of invalid roots. For marked \(a\ge\sqrt M\) and neighboring \(b\le M\), put \(L=4+\sqrt{\log(2\sqrt M)}\). Then \(a<3b/L\). With \(d=z-b>0\),
\[
  d=\frac{a^2-D}{z+b}<\frac{a^2}{2b}<\frac{3a}{2L}
     \le \frac{9M}{2L^2},\qquad
  a^2=D+d(2b+d)\le D+3Md
\]
for large \(M\). Thus for each \(d\le T=9M/(2L^2)\) the number of choices of \(a\) is \(O_C(\rho_D(d)(\sqrt{M/d}+1))\), where \(\rho_D(d)\) counts roots of \(a^2\equiv D\bmod d\). Once \(a,d\) are fixed, \(b\) is determined. The standard root-count mean \(\sum_{d\le T}\rho_D(d)=O_D(T)\) gives
\[
 \#\{(a,b):a\text{ marked},\,\sqrt M\le a,\,b\le M,\,a\sim b\}
       \ll_C \sqrt{MT}+T\ll_C M/L.
\]
For the mean, away from the fixed bad primes use \(\rho_D=(1*\chi_D)*\mu_{\rm square}\), with \(\mu_{\rm square}(n)=\mu(k)\) on \(n=k^2\) and zero otherwise, and restrict all terms to the good primes. The fixed nonprincipal character has bounded partial sums, so the \(1*\chi_D\) summatory function is \(O_D(T)\). The square terms and the bounded root counts at the finitely many bad prime powers preserve this bound by absolute summation. For \(a<\sqrt M\), the divisor bound on \(a^2-D\) gives \(O_{C,\epsilon}(M^{1/2+\epsilon})\) neighbors in total. Hence deleting **all** neighbors of \(G\) costs \(O_C(M/\sqrt{\log M})\) points of \(B\) through \(M\). The independent bank \(A_0=G\cup (B\setminus N(G))\) has the claimed count.

## Add consecutive runs without degrading the rate

The consecutive-root-window theorem provides, for every sufficiently large \(X\), a mutually independent interval of length at least \(c_C X^{1/3}\) inside \([X,2X]\). Choose a subinterval of length \(\lfloor c_C X^{1/3}\rfloor\). Take \(X_1,X_2,\ldots\) at least geometrically increasing and choose each new interval beyond all neighbors of the preceding finite union. This is possible because a fixed root \(a\) has finitely many neighbors: \(z-b\) divides the fixed nonzero integer \(a^2-D\). Denote the union of the selected intervals by \(U\).

Set \(A=U\cup(A_0\setminus N(U))\). If a root within the interval at scale \(X\) has a neighbor \(b\le M\), then \(X\le O_C(M^2)\), since the factors of \(b^2-D\) bound its largest possible neighbor by \(O_C(b^2+1)\). Each selected interval has \(O_C(X^{1/3})\) roots, each of degree \(O_{C,\epsilon}(X^{2\epsilon})\). With \(\epsilon=1/24\), the summable geometric sequence of scales \(X\ll_C M^2\) contributes at most \(O_C(M^{5/6})\) deletions through \(M\). This is smaller than the established error. Thus \(A\) contains arbitrarily long runs and retains the pointwise lower count.
