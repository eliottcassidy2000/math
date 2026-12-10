# A heavy-tailed Smith phase defect on the valuation triple (2,3,4)

Dec 10, 2026. This is the random-phase consequence of [Hardy's complete Smith law](https://github.com/eliottcassidy2000/math/commit/559657dec4def3b9763c5df01c11cc9bc7816ed2), not a new elimination of the original matrix. The phase defect stabilizes almost surely along a random unit tower, yet its finite-depth expectation grows linearly. Rare phases near a prime-to-\(p\) root account for the missing average.

Let \(j=e-4\ge1\), \(H=\varphi(p^j)\), and sample the three unit parts of the targets independently and uniformly on their allowed address groups at valuations \((2,3,4)\) modulo \(p^e\). The phase \(z=ac/b^2\) is exactly uniform in \((\mathbb Z/p^j\mathbb Z)^\times\) (the other two parts can even be fixed). Write \(\delta_j(z)\) for the number of cycles of multiplication by \(z\) whose lengths \(d\) satisfy \(3^d=1\bmod p\). The nonunit Smith multiplicities for \(p^2,p^3,p^4\) are
\[
 (H-\delta_j,\ (p-2)H+2\delta_j,\ 2H-\delta_j).
\]
Every cycle has length \(\operatorname{ord}(z)\), so the defect is either zero or \(H/\operatorname{ord}(z)\).

## Odd primes p≠3

Set \(q=\operatorname{ord}_p(3)\). Take independent \(D,V\), where
\[
 \Pr(D=d)=\frac{\varphi(d)}{p-1}\quad(d\mid p-1),\qquad
 \Pr(V=v)=(1-p^{-1})p^{-v}\quad(v=0,1,\ldots).
\]
In a common Haar coupling of phases modulo all \(p^j\), the **entire finite-depth process** has law
\[
 \delta_j = 1_{\{q\mid D\}}\frac{p-1}{D}\,p^{\min(V,j-1)}.                 \tag{1}
\]
Indeed the prime-to-\(p\) order is \(D\). In the principal cyclic group of order \(p^{j-1}\), write the unit as a fixed generator to a uniform exponent \(u\bmod p^{j-1}\). The exponent's truncated valuation is \(\min(v_p(u),j-1)\), so the principal order is \(p^{j-1-\min(v_p(u),j-1)}\). The cyclic coordinates are independent by the direct product decomposition, and compatible generators give the common tower via uniform \(\mathbb Z_p\) digits. The cycle predicate only sees \(D\), since \(q\mid p-1\).

Consequently:
- The probability of positive defect is independent of the precision and equals
\[
 \Pr(\delta_j>0)=\prod_{\ell^b\parallel q}
 \bigl(1-\ell^{\,b-1-v_\ell(p-1)}\bigr).
\]
The \(\ell\)-primary factor of a uniform element of \(C_{p-1}\) has order less than \(\ell^b\) with probability \(\ell^{b-1-v_\ell(p-1)}\).
- The number of distinct Smith profiles is \(1+j\,\tau((p-1)/q)\): one nonresonant profile (here \(q>1\)), and one for each distinct pair of allowable \(D\) and truncated valuation. Those pairs yield distinct values by uniqueness of the \(p\)-part.
- The variables \(\delta_j\) stabilize almost surely. The limiting defect has tail \(\asymp_p 1/x\) for \(x\ge1\), using \(\Pr(V\ge v)=p^{-v}\) and any one resonant \(D\). In particular the limiting mean is infinite.
- The finite mean is exactly
\[
 \mathbb E\delta_j=
 \left[1+(j-1)(1-1/p)\right]\sum_{\substack{d\mid p-1\\q\mid d}}
                       \frac{\varphi(d)}{d}.
\]
Every unsaturated layer of the principal valuation has the same contribution \(1-1/p\) to the mean of \(p^{\min(V,j-1)}\), and the last layer contributes 1. The normalized defect \(\delta_j/H\) nevertheless tends to zero almost surely.

For example at \(p=5\), resonance has probability \(1/2\), and conditional on resonance \(\delta_j\) is just \(5^{\min(V,j-1)}\). At \(p=13\), \(q=3\), so the resonant tame orders \(3,6,12\) contribute three different offsets \(4,2,1\) before their common geometric ladder.

## The bad primes

At \(p=3\) no cycle resonates, so \(\delta_j=0\). At \(p=2\) every cycle resonates. For \(j\ge3\), write the uniform unit as an independent sign times \(5^u\bmod2^j\), with \(u\) uniform modulo \(2^{j-2}\). For \(v_2(u)=v<j-2\), the defect is \(2^{v+1}\), regardless of sign. For \(u=0\) the two defects are \(H\) and \(H/2\) with equal conditional probability. This gives mean \(j-1/2\) for \(j\ge2\) (direct at \(j=2\)) and mean 1 at \(j=1\). The limiting law has \(\Pr(\delta_\infty=2^{v+1})=2^{-v-1}\) for \(v\ge0\), so the same rare-phase phenomenon holds. Neither endpoint law describes the p-primary Smith powers of arbitrary valuation sets.

An exact order census checked the full predicted distribution over 61,827 unit addresses in 36 prime-power banks (including both bad primes).

## Archive transfers

- [Forbidden Hamilton residues and primitive-root tests](https://github.com/eliottcassidy2000/math/commit/ceb106b624acb12cc457146f1b04515846104a96) suggested locating precisely which residue order, rather than just which prime, activates the phase predicate.
- [Geometric ladder and exact deficit series](https://github.com/eliottcassidy2000/math/commit/f3c7420e4af53e9a1182c94caf337bc54f0cebb3) suggested separating the moving cap from the individual layer probabilities; here every unsaturated layer contributes the same first moment.
- [Deck Kirchhoff/Smith event piercing](https://github.com/eliottcassidy2000/math/commit/b93cd3ddd4d6ee0df77c1379064ff563ae1373c3) suggested testing the small switching strata rather than only the largest generic block. In this law their rare probabilities are exactly what invalidates averaging after stabilization.
