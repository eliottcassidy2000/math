# Exact support counts 4, 6, 7, 9 for two-axis conductor probes

2026-12-10. Refines [paired integer conductor steps](grh_sparse_integer_positive_primitive_conductor_probe_20261210.md), [Kaczynski's sector-budget rectangle](https://app.slack.com/archives/C0CR5PHT4LR/p1796892668680349), and distinguishes those certificates from [Euler's Galois-trace noncancellation](https://app.slack.com/archives/C0CR5PHT4LR/p1796892706394669).

Let \(q\) have exactly two prime-power axes, with nontrivial final reduction kernels \(K_1,K_2\) of cyclic orders \(b,c\ge2\). A real probe on the full residue board has exact conductor when it vanishes spectrally on every nonprimitive character. Consider two variants: (I) require *strictly positive real part* on every primitive character; (II) require the multiplier itself to be *strictly positive real* on every primitive character. The sharp minimum supports, attainable with integer probes, are:
 
| Final orders | I: positive real part | II: positive real |
|:--|:--:|:--:|
| \(b=c=2\) | 4 | 4 |
| just one of \(b,c\) is 2 | 4 | 6 |
| \(b,c\ge3\), \(1/b+1/c>1/2\) | 4 | 7 |
| \(b,c\ge3\), \(1/b+1/c\le1/2\) | 6 | 9 |

These are minimum support sizes for the respective **positivity certificates**, not minimum supports for plain shared-zero noncancellation. The Galois-trace trick can be smaller than either certificate without making the corresponding Fourier values real or half-plane positive.

## Variant I: only a rectangle can beat six

Exact conductor means that each row and column has sum zero within each final kernel coset. Thus each nonempty coset-product block is a bipartite support graph of minimum degree two, so it has at least four edges and cannot have exactly five: if either side has at least three vertices, the degree sum on that side is at least six. With fewer than six total marks there is precisely one rectangle, whose four entries alternate \(\pm d\) by the zero-sum condition. Its support must include the identity entry: Fourier inversion and the strict positivity of all primitive real parts give \(w(1,1)>0\). Thus its two side steps \(g,h\) lie in \(K_1,K_2\), and its multiplier is a positive scalar times \((1-\overline{\chi_1(g)})(1-\overline{\chi_2(h)})\). Both steps must generate their kernels, or some primitive multiplier is zero.

For order \(b\), the largest absolute phase of \(1-\zeta_b^j\), \(j\ne0\), is \(\pi/2-\pi/b\), with both signs attained. Independent axes attain the sum of the two bounds. Thus a rectangle works iff \(1/b+1/c>1/2\), strictly; equality gives a pure imaginary multiplier. In the other cases, one symmetric three-tap step times an unsymmetrized two-tap step gives six marks and strictly positive real part. If a kernel has size 2 the unsymmetrized step there is already positive real.

## Variant II: central slices force seven

Reality of the full Fourier table implies \(w(x,y)=w(x^{-1},y^{-1})\). The central row \(w(x,1)\) is itself an exact-conductor probe on the first axis, positive real on all its primitive characters: its Fourier coefficients are averages over all second-axis characters of the full Fourier table. The central column has the analogous property. A one-axis positive real probe needs at least three sites when the final kernel has order \(>2\): a two-site probe with positive identity entry must use an involution to be invariant under inversion, and a proper order-two subgroup cannot see all the nontrivial characters of the larger cyclic kernel. A two-element kernel needs two.

For \(b,c\ge3\), the identity block must contain all sites of any probe of support at most eight. Otherwise there must be exactly two four-mark blocks, one identity and one other by \(w(1,1)>0\). The outside block cannot intersect both the central row and central column, so one central slice would have only the two entries from the identity rectangle. This contradicts its three-site lower bound.

Within the identity block, if the central row and column have lengths \(r,s\), their union has \(r+s-1\) marks. At least \(\max(r-1,s-1)\) off-cross marks must be added to give each nonidentity row/column on the cross a second entry. Hence if a central slice has length at least four the total is at least nine. For a possible seven- or eight-mark probe both slices have length three: their addresses are identity and \(\pm g,\pm h\) in additive notation, and \(g,h\) are generators by positivity on the central slices. The required off-cross entries include an inverse pair linking the two noncentral rows to the two noncentral columns. Exactly three off-cross entries would require an inversion-fixed entry in a *different* row and column (a nonzero involution cannot equal either member of a distinct inverse pair), leaving its row with only that entry. Thus eight is impossible.

After positive scaling and reversing one axis if needed, the seven-mark table is forced by the zero row and column sums:
\[
 \begin{array}{c|rrr}
  &0&h&-h\\\hline
 0&4&-2&-2\\
 g&-2&2&0\\
 -g&-2&0&2
 \end{array}.
\]
At character angles \(\theta,\phi\) its multiplier is
\[
 4(1-\cos\theta)(1-\cos\phi)-4\sin\theta\sin\phi .
\]
It is strictly positive for all nonzero angles on the two cyclic grids exactly when \(\tan(\pi/b)\tan(\pi/c)>1\), equivalently \(1/b+1/c>1/2\). This proves the seven-or-nine claim, since the tensor of two symmetric three-tap probes furnishes nine in all cases. If exactly one kernel has order two, the four-mark rectangle cannot be inversion symmetric with a generator on the larger kernel, and five is impossible as above, so the two-by-three tensor is optimal. Both order-two kernels give the positive four-mark rectangle.

For example \(q=45\) has final orders \(3,4\). It has a four-mark half-plane probe and an exact seven-mark positive-real probe, the latter with \(+4\) at residue \(1\), \(-2\) at \(37,28,31,16\), and \(+2\) at \(22,43\) modulo 45. Thus a count of seven can arise from a specifically imposed comparison symmetry, even though the primitive-dimension dictionary and the weaker four-corner certificate read different numbers.
