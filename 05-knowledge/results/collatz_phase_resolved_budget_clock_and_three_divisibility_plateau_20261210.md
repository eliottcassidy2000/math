# Collatz budget clocks: marking the phase can restore memory

December 10, 2026. [Hadamard's odd-budget identity](https://github.com/eliottcassidy2000/math/commit/99207f284caa2c69a764092b0d05c05fe6022930) erases the initial residue at full periods even after fixing the number of odd branches. Refine the word further: record a separate budget for each time class modulo \(d\). The resulting clock preserves or loses that exact erasure according to **whether 3 divides \(d\)**.

Let \(a\ge1\), \(L_a=2\cdot3^{a-1}\), \(K=\operatorname{lcm}(d,L_a)\), and \(s=\min(a,1+v_3(d))\). At step phase \(t\pmod d\), attach a variable \(z_t\) to the branch \(x\mapsto(3x+1)/2\); the other branch is \(x\mapsto x/2\). The variable coefficients count words with the exact vector of odd budgets, rather than imposing a probabilistic interpretation on those words.

On the quotient by functions of phase alone, the weighted transfer \(\overline{\mathcal T}\) satisfies the polynomial matrix identity
\[
 \boxed{(\overline{\mathcal T}^{K}-I)^s=0.}
\]
Over the field of independent phase indeterminates the exponent \(s\) is sharp. For \(k=qK+r\) with \(0\le r<K\), the unnormalized difference of output count vectors for any two starts of the same phase, in each fixed budget vector, is consequently polynomial in \(q\) of degree at most \(s-1\). When \(3\nmid d\), it is exactly the difference at \(r\) steps with those same budgets. In particular at complete periods, every nonzero phase-budget vector erases the starting residue if \(3\nmid d\) (and also at depth \(a=1\) for any \(d\)). For \(3\mid d\) and \(a\ge2\), some phase-resolved budget counts retain memory at arbitrarily many complete periods. Combining all phase variables recovers the unphased semisimple identity.

## Fourier layers with a clock attached

Work on functions of \((x,t)\in\mathbb Z/3^a\times\mathbb Z/d\):
\[
 \mathcal T f(x,t)=f(x/2,t+1)+z_t f((3x+1)/2,t+1).
\]
The phase-only functions form an invariant space. Their quotient is exactly what is seen by differences of initial point masses at one phase. Filter the quotient by which \(3\)-power the residue coordinate needs. In a primitive layer \(j\), use the basis consisting of primitive residue characters times phase indicators. The unweighted branch acts as a permutation advancing the character frequency by multiplication by \(2^{-1}\) and the phase-indicator index by \(-1\). Its orbits have length
\[
 K_j=\operatorname{lcm}(d,2\cdot3^{j-1}).
\]
The marked branch has the same phase displacement but drops one residue layer and multiplies by the phase weight and an additive character. Thus the upper quotients have eigenvalues the \(K_j\)-th roots of unity. The initial lengths \(K_j\) remain constant up to level \(1+v_3(d)\); after that they grow by exactly three at each level.

On a growing level, a root already present below satisfies \(\omega^{K_{j-1}}=1\). In its Fourier eigenvector group orbit indices into triples separated by \(K_{j-1}\). Within a triple the phase indicator is identical (since \(d\mid K_{j-1}\)), so the multiplier \(z_t\) is common. The lower frequency is also identical. The three additive phases are consecutive powers of a primitive cube root, since \(K_{j-1}\) is divisible by \(L_{j-1}\) but not \(L_j\). Hence the marked branch cancels on that eigenvector even with the phase weights. This is the packet cancellation in the [unphased clock](collatz_residue_clock_exact_jordan_and_wieferich_plateau_20261210.md), with the time register explicitly preserved. New phases lift uniquely after correcting in the lower filtered space, where they are absent. Thus each growing level adds a semisimple invariant complement. On the initial plateau of \(s\) levels, \(\overline{\mathcal T}^{K}-I\) lowers the filtration because every graded permutation has period dividing \(K\). This proves the displayed identity for every choice of phase weights.

## Why the plateau really makes Jordan chains

On an adjacent pair of plateau levels \(j,j-1\), \(j\ge2\), the frequency-and-phase orbit projects bijectively to a lower orbit. The projected coupling from an upper eigenline to the lower line of the same phase \(\omega\) is a scalar multiple of
\[
 \sum_{i=0}^{K_1-1} z_{t_i}\exp(2\pi i\,k_i/(2\cdot3^j)),
\]
where the division by 2 in the exponent means the modular inverse and \(t_i\) is the input phase in the marked branch. The starting normalization can multiply this expression by a nonzero root without changing its nonvanishing. If \(d\) is even, each variable occurs once since \(K_1=d\). If \(d\) is odd, each occurs twice since \(K_1=2d\), and the two roots in its coefficient cannot sum to zero: their orders are odd. Thus the projected coupling is nonzero over the field of the phase variables. Every lower orbit receives an upper orbit, giving surjectivity on these adjacent eigenspaces.

As usual this is the induced graded map of \(\overline{\mathcal T}-\omega\) on the generalized eigenspace of \(\omega\): changing a lift by a lower vector adds a term killed by projection to the matching lower line. Composing the surjections produces a chain through all \(s\) levels for every plateau phase. More precisely the number of its Jordan blocks of length at least \(h\) in the plateau is
\[
 \frac{d\,\varphi(3^{s-h+1})}{K_1},\qquad 1\le h\le s,
\]
by taking rank differences of the successive powers. This proves generic sharpness and shows exactly why identifying all phase variables can restore the earlier diagonalization.

## Coefficient consequences and a minimal example

For \(k=qK+r\), expand
\[
 \overline{\mathcal T}^{\,k}
 =\overline{\mathcal T}^{\,r}
  \sum_{h=0}^{s-1}\binom{q}{h}(\overline{\mathcal T}^{K}-I)^h .
\]
Taking the coefficient of a prescribed budget monomial counts precisely its admissible words. Evaluating against a difference of two starts at the same phase kills the omitted phase-only functions. This proves the exact count statement. When \(s=1\), the conditioned total-variation bound is the ratio of the numbers of budget-compatible words in the two windows, \(\prod_t\binom{r_t}{b_t}/\prod_t\binom{k_t}{b_t}\), with \(r_t,k_t\) the respective numbers of visits to phase \(t\).

For \(d=3,a=2,k=6q\), allow just one odd step and require it in one specific phase. Its address in the output has the form \(2^{-k}(3x+2^j)\) with the position exponent \(j\) fixed modulo 3. The two possible addresses modulo 9 are opposites (because \(2^3=-1\bmod9\)), each repeated \(q\) times. A pair of such addresses is not invariant under translation by \(3\mathbb Z/9\), so differences between starts survive, growing linearly in the unnormalized counts. Forgetting the phase merges all three pairs and restores exact erasure. This specifies a real difference between one count and several marked counts in the residue model, without assuming that a deterministic positive orbit samples such words.
