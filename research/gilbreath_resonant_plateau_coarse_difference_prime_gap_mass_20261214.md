# Coarse differences charge an actual low-curvature odd-height plateau to prime-gap mass

The [constant-diamond-row theorem](https://github.com/eliottcassidy2000/math/blob/869fa612aa9e6e647e74b4078666081f40daea67/research/gilbreath_odd_prime_row_curvature_period_veto_20261214.md) works modulo an odd prime and needs either nonmultiples or changes in curvature. If the integer strip really is \(\{0,h\}\)-valued, one can instead charge its nonzero cells to the **total of its input half-gaps**. This rules out a long actual strip under a substantial but explicit restriction on its signed rows. No max-gap assumption or zero-location hypothesis is used.

## A deterministic mass bound

Use one trapezoid of depth \(r\) with \(L\) output starts (indexed \(0,\ldots,L-1\)). Suppose the comparison signs at each level are spatially constant or alternating, with the choice allowed to vary by level. As in the cited theorem, with the alternating sign gauge \(J(i)=(-1)^i\), the exact transfer is an overall sign times
\[
 J^\theta (S-1)^A(S+1)^B,\qquad A+B=r.
\]
If the output is \(h\mathbf 1_E\) in exact heights, with \(h>0\), absorb the output gauge by working with \(J^\theta g\), where \(g\) is the actual input half-gap sequence. The identity \(SJ=-JS\) swaps \(S-1\) with \(S+1\) up to sign when \(\theta=1\). Write \(k=A\) for \(\theta=0\) and \(k=B\) for \(\theta=1\). Thus for \(w=(1+S)^{r-k}J^\theta g\),
\[
 (S-1)^k w=\pm h\mathbf 1_E.
\]
The sign on the right is one global sign. In particular the \(k\) being charged is the multiplicity of the root matching the sign of the forcing, not the larger of the two root multiplicities.

For any positive integer stride \(q\), put \(M=k(q-1)\) and let \(B_q\) count the sites in \(E\) between \(M\) and \(L-1-M\). Then
\[
 \boxed{\ h q^k B_q \ \le\ 2^r\sum_{i=0}^{L+r-1}g_i.\ }
\]
Indeed \((S^q-1)^k=(1+S+\cdots+S^{q-1})^k(S-1)^k\). The latter factor is one fixed sign on all bright sites and zero elsewhere. When summing the moduli of coarse differences over starts \(0,\ldots,L-1-M\), each central bright site contributes all \(q^k\) terms with that sign (multiplicities included). On the other side the \(\ell^1\) norm of the filter \((S^q-1)^k(1+S)^{r-k}\) is at most \(2^r\); sum over the finite input window, using that modulation by \(J^\theta\) preserves input absolute values. This proves the inequality. It remains valid for \(k=0\), but in that case it makes no growing-stride gain.

This uses the geometry of a *single entire strip*, not a union of signs chosen independently at each output. A phase-compatible source is essential: a genuinely varying signed \(\pm h\) on the forcing side can cancel when summed and the proof does not count it as nonnegative mass.

## An unconditional exclusion on real prime ranks

Fix \(0\le u<v\le1\), \(\delta>0\), \(\eta>0\), and a positive **odd** integer \(h\). For large \(N\), there is no strip over all output starts \([N^u,N^v]\) on the actual odd-prime half-gaps satisfying all of:
- \(2\log_2N\le r\le N^{v-\delta}\);
- every comparison row has a single spatial sign phase as above, and the resonant multiplicity \(k\) is at least \(\eta r\);
- every output is either 0 or \(h\).

Choose a fixed stride \(q\ge2^{2/\eta}\). Trimming \(M=O_\eta(r)\) addresses near each end still leaves an interior power-rank band with lower exponent strictly between \(\max(u,v-\delta)\) and \(v\), and upper exponent strictly above that lower exponent and below \(v\). The [unconditional growing-row affine-rank theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/4f18045a987e35a758d504e2a0694c1a36db321e/abstract-concepts/gilbreath-growing-affine-rank-and-fold-cube-divided-carry.md), even just its width-one case, gives an odd output in that interior, choosing its exponent slack smaller than the residual depth margin. Thus \(B_q\ge1\). The mod-two statement is exact for the true absolute fold; odd \(h\) is how it identifies an integer bright site in this particular plateau. By the prime number theorem the total half-gap mass in the trapezoid is \(O(N^v\log N)\), since the number of input gaps reaches rank at most \(N^v+r+O(1)\). But \(q^k/2^r\ge2^r\ge N^2\). The deterministic inequality is impossible for large \(N\).

In particular a fully alternating chart has \(k\ge(r-1)/2\) regardless of the output gauge, so the exclusion applies to either odd height 3 or any other fixed odd height. No such quantitative conclusion follows here when the forcing root has small multiplicity, and arbitrary comparison-row curvature is still open. The hypothesized moving 6→2 collar is not known to meet these assumptions; this is not a proof of Gilbreath.

The decisive separation is from the [quadratic and higher polynomial wheel barrier](https://github.com/eliottcassidy2000/math/blob/ef03868fe743190a1bef092d6906d355269f5065/research/gilbreath_actual_gap_wheel_period_obstruction_and_quadratic_barrier_20261214.md): a template can pass all local prime-residue filters yet require too much physical span to support the same coarse signed forcing. The [Pascal phase carrier](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) retains which phase is charged before throwing away integer heights.
