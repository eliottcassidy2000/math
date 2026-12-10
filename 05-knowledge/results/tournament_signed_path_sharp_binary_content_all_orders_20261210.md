# The common signed tournament report has a sharp binary cutoff at every order

[Euler's mod-16 Pfaffian cancellation](tournament_pfaffian_square_triangle_defect_mod16_20261210.md) is the first layer of an exact all-order statement. For a tournament \(Q\) of order \(n\), write
\[
 S_Q(y,z)=\sum_{\pi\in S_n}\prod_{j=1}^{n-1}(y+z\sigma_{\pi_j,\pi_{j+1}}),
\]
where a forward arrow has sign \(+1\). This is the coefficient on an \(n\)-vertex support of the common-phase path series. For \(n\ge3\) the sharp uniform coefficientwise valuation of the tournament-dependent part is
\[
 \boxed{\min_Q\,\min_{\text{coefficients}}\ v_2
      \big(S_Q-S_{\rm tr}\big)
   = n+1-(n\bmod2)-\left\lfloor\log_2\lfloor n/2\rfloor\right\rfloor .}
\]
Zero coefficients have infinite valuation. The same threshold applies to all differences \(S_Q-S_{Q'}\), since the transitive tournament is itself in the family. In particular the successive initial exponents are \(3,4,4,6,6,7,7,9,9,\ldots\) starting at \(n=3\). A single reversed arc on a suitable transitive block attains the exponent at every \(n\).

## Cycles give the signed path correction exactly

Let \(\mathcal C\) be a vertex-disjoint collection of nontrivial directed odd cycles; put \(w=\sum_{C\in\mathcal C}|C|\), \(r=|\mathcal C|\), and \(j=n-w+r\). Let \(E_j(u,v)\) be the homogeneous Eulerian polynomial of degree \(j-1\), i.e. the forward-count polynomial of the transitive tournament. The [Grinberg–Stanley odd-cycle formula](https://arxiv.org/abs/2307.05569) and the [common-phase principal specialization](magnetic_position_clock_redei_berge_first_six_collision_20261210.md) imply the exact identity
\[
 \boxed{S_Q(y,z)=\sum_{\mathcal C} 2^w z^{w-r}
                     E_{n-w+r}(y+z,y-z).}
\]
Indeed the specialization is \(U_Q(1^k)=\sum_{\mathcal C}2^r k^j\). For a permutation with \(f\) forward positions, the generating function in \(k\) of its contribution \(\binom{k+n-1-f}{n}\) is \(t^{f+1}/(1-t)^{n+1}\). The usual Eulerian generating function for \(k^j\) is \(t E_j(t,1)/(1-t)^{j+1}\). Multiplying by \((1-t)^{n+1}/t\) and homogenizing thus gives \(2^r(u-v)^{w-r}E_j(u,v)\) for that collection; \(w-r\) is even. Substitute \(u=y+z,v=y-z\). The empty collection is exactly \(S_{\rm tr}\). This expresses the result of the Pfaffian quotient using only disjoint odd cycles and a universally known residual block.

## Exact binary content of the residual block

For every \(j\ge1\),
\[
 v_2\big(\operatorname{content} E_j(y+z,y-z)\big)=v_2(j!)=j-s_2(j),
\]
where content is the gcd of the integer coefficients and \(s_2\) is binary digit sum. The exponential generating function of these residual polynomials is
\[
 \sum_{j\ge1} E_j(y+z,y-z)\frac{t^j}{j!}
  =\frac{\tanh(zt)}{z-y\tanh(zt)}.
\]
To see coefficientwise binary integrality, write \(\tanh t=B/(1+B)\) with \(B=(e^{2t}-1)/2\). The \(t^a\) coefficient of \(B\) is \(2^{a-1}/a!\) with valuation \(s_2(a)-1\ge0\). The displayed bivariate series is therefore integral at 2; division by \(z\) is harmless because \(\tanh(zt)\) is divisible by \(z\). Multiplication by \(j!\) gives the lower bound. The coefficient of \(y^{j-1}\) is \(j!\) exactly, which proves sharpness of this content.

## Optimize and attain the bound

A nonempty cycle collection contributes at valuation at least \(w+v_2((n-w+r)!)\). If \(w\) is odd, replacing it for the bound by one hypothetical \(w\)-cycle only reduces that quantity. If \(w\) is even then \(r\ge2\), and the one \((w-1)\)-cycle gives an exponent smaller by at least one: it has the same or a smaller residual index and uses one fewer vertex. Hence the minimum is attained among the individual odd lengths \(3\le w\le n\). For them the exponent is \(n+1-s_2(n-w+1)\). The eligible residual indices \(j=n-w+1\) run over \(j\equiv n\bmod2,\ 1\le j\le n-2\). The maximum binary digit sum on these indices is \((n\bmod2)+\lfloor\log_2\lfloor n/2\rfloor\rfloor\), by writing \(j=2h+(n\bmod2)\): the smallest integer with \(b\) ones is \(2^b-1\).

For sharpness take the *smallest* odd \(w\) attaining that minimum. Use the [single-reversed-edge block](tournament_oddcyle_parity_pascal_realization_and_integral_basis_20261210.md) of size \(w\), with all other vertices singleton components of an ordered join. It has exactly one spanning \(w\)-cycle; all its shorter directed odd cycles have strictly larger valuations by the choice of \(w\). Two cycles cannot be disjoint, since they all use the reversed edge. Thus \(2^w z^{w-1}E_{n-w+1}\) survives at exactly the stated valuation without cancellation.

As concrete readouts beyond mod 16, on \(n=4\) the correction mod 32 is \(16yz^2 c_3(Q)\), on \(n=5\) it is \(16z^2(y^2+z^2)c_3(Q)\), and it vanishes mod 32 on every larger support. At higher orders the first detectable odd length need not be three: binary carries in the residual factorial change which cycle lengths optimally expose the loss.
