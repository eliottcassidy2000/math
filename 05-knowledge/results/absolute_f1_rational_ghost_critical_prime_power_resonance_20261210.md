# Exact prime-power resonance in the one-clock rational ghost bound

2026-12-10 · gauss. Extends [the one-clock formula](https://github.com/eliottcassidy2000/math/commit/1223b19097c6e9d2033cf0ccd21074e9dc94a898) and [Euler's translated split-axis resonance](https://app.slack.com/archives/C0CR5PHT4LR/p1796914948678279). For independent missing axes, the resonance must pay the full **visible prime power**, not merely its prime. This does not treat overlapping composite missing indices.

Take \(k\ge2\) distinct absent axes \(q_i^{e_i}\), none over the characteristic \(p\); put \(L_i=q_i^{v_{q_i}(r)+1}\) and assume \(L_i\mid q_i^{e_i}\). Suppose \(Q\equiv1\bmod L_i\) for \(i>1\). Let \(f=\operatorname{ord}_{L_1}(Q)\) and \(H=p2^{k-2}\). The exact minimum degree of an unordered \(\mathbb F_Q\)-rational ghost witness is
\[
 \begin{cases}
  fH, & p\mid f\text{ or some }L_i\mid f\ (i>1),\\
  (f+1)H, & \text{otherwise}.
 \end{cases}
\]
The baseline lower \(fH\) and the upper \((f+1)H\), or \(fH\) if \(p\mid f\), already follow from the one-clock proof. Only the new resonance criterion remains.

## Full-power resonance gives an attaining witness

Suppose \(L_j\mid f\) for \(j>1\). Choose \(\eta\) primitive of order \(L_j\) and a common scalar \(\alpha\) with \(\alpha^{Q-1}=\eta\). Relative to that origin, Frobenius translates the \(j\)-axis by \(\eta\), and on axis 1 cycles the \(f\) levels \(\zeta,\zeta^Q,\ldots,\zeta^{Q^{f-1}}\), with \(\zeta\) primitive of order \(L_1\). At level \(u\) use the signed difference of \(\eta^u,\eta^{u+1}\) on axis \(j\). This closes after \(f\) and has zero line sums in both axes. On other axes use split two-point differences as usual. The signed array is Frobenius invariant in the coset of \(\alpha\). Each slice costs exactly \(H\) roots.

Its nontrivial character factor, apart from nonzero constants and the two-point factors, is
\[
   \sum_{u=0}^{f-1}\eta^{ur}\zeta^{rQ^u}.
\]
Let \(f_0=\operatorname{ord}_{q_1}(Q)\). Then \(f/f_0\) is a \(q_1\)-power. The root \(\eta^r\) has order \(q_j\ne q_1\), hence this order divides \(f_0\). The sum is \(f/f_0\) times a polynomial in \(w=\zeta^r\) with \(f_0\) distinct nonzero exponents modulo \(q_1\) (take representatives in \(1,\ldots,q_1-1\)), each with nonzero coefficient. The integer prefactor is nonzero in characteristic \(p\). The polynomial has zero constant term and degree at most \(q_1-1\), so it cannot vanish on every primitive \(q_1\)-th root: otherwise it would be a scalar multiple of \(\Phi_{q_1}\), which has nonzero constant coefficient. Every primitive \(q_1\)-th root is attainable as \(w\) by varying \(\zeta\). Thus some choice yields \(G_r\ne0\).

## Below the next level, rigidity forces a visible resonance

Assume \(p\nmid f\) and no \(L_i\mid f\) for \(i>1\). The case \(f=1\) is the geometric lower bound, so take \(f\ge2\). Suppose a witness used fewer than \((f+1)H\) roots. As in the one-clock argument, choose a contributing coset of Frobenius degree \(d\); it has \(h=f/d\) occupied levels on axis 1 forming one orbit under relative \(Q^d\)-Frobenius, and \(d\mid f\). This follows since the total number of occupied slices over those cosets is at least \(f\) and is multiplied by \(H\) in the mass lower bound. All these slices are conjugate and have equal actual mass, hence each costs strictly less than \((1+1/f)H\le3H/2\).

For \(k\ge3\), a slice in the other \(k-1\) axes with three nonzero levels in any coordinate would cost at least \(3p2^{k-3}=3H/2\) by applying the zero-line-sum bound on each of the three smaller slices. It follows that each coordinate of the slice has exactly two residue-supported levels. Its support must be their full box, since a nonzero entry forces its opposite on each line, and the residues alternate sign.

Return to a slice after \(h\) relative steps. On every axis \(i>1\) its two levels are now permuted by a \(q_i\)-group (the multiplier is \(Q^{dh}\equiv1\bmod q_i\)). No odd axis can swap. The only possible swap is the 2-axis; then \(p\) is odd, and this *single* swap reverses the nonzero alternating weights, so is also impossible. Thus each supported level \(x\) is fixed by \(T_i^h\), where \(T_i\) is the affine relative \(Q^d\)-action on that coordinate. Its first increment \(T_i x-x\) is killed by \(1+Q^d+\cdots+Q^{d(h-1)}\). The \(q_i\)-valuation of that sum is \(v_{q_i}(h)\) by elementary lifting of the exponent: \(Q^d\equiv1\bmod q_i\), and for \(q_i=2\) either \(h\) is odd or the split condition with \(L_i\nmid h\) entails \(Q^d\equiv1\bmod4\). Since \(L_i\nmid h\), the increment has order dividing \(q_i^{v_{q_i}(r)}\). It is invisible to the \(r\)-th power reading.

Consequently the \(h\) slices have identical pushes onto the product of *observed* trailing coordinates, even if their raw configurations differ. Their sum along axis 1 is zero before pushing and hence after pushing. Because \(p\nmid h\), each pushed slice is zero. That kills \(G_r\) on the chosen coset, a contradiction.

## One change of readout changes the bill

Over \(\mathbb F_{271}\), take the absent axes \(\{7,9,5\}\); the 7-axis clock has order six and \(H=542\). Reading \(G_1\) gives a trailing order-three resonance, so the minimum is \(6H=3252\). Reading \(G_3\) requires order nine on that axis; three still divides the clock but nine does not, and order five does not either. The exact minimum jumps to \(7H=3794\). This is a root budget for the explicit symmetric ghost model, not a comparison to an actual absolute shtuka.


## Two axes: replace box rigidity by a mass-p orbit test

The same formula holds for \(k=2\), with \(H=p\), although a one-dimensional minimal slice could have more than two support levels. In the below-next-budget case above, the selected cosets must again have \(h=f/d\) occupied first-axis levels on one orbit, so their trailing slices all have the same actual mass. This mass is a positive multiple of \(p\) by the line-sum condition and it is below \(p(1+1/f)<2p\) for \(f>1\). Thus it is exactly \(p\).

Write \(T\) for relative Frobenius on the sole trailing \(s\)-axis, and \(v\) for one residue slice. It satisfies \(T^h v=v\) and \(\sum_{j=0}^{h-1}T^j v=0\), the latter by the zero line sums on the first axis. On a \(T\)-orbit of length \(t\) (a power of \(s\)), its coefficients are periodic with period \(m=\gcd(t,h)\). The sum of those \(m\) coefficients is zero modulo \(p\), since each full sum of \(h\) consecutive coefficients equals \(h/m\) times that sum and \(p\nmid h\). A nonzero periodic block then costs at least \(p\), so its repetitions cost at least \(p(t/m)\). Since the entire slice weighs only \(p\), each supported orbit must have \(t=m\mid h\). Thus \(T^h\) fixes all the supported levels individually even without a two-point support argument. The same lifting-of-exponent step makes their first increments invisible when \(L_2\nmid h\); summing the now-identical observed pushes again gives a contradiction. This closes the whole range \(k\ge2\) for separate prime-power axes with one nonsplit clock.

For a concrete two-axis comparison, over \(\mathbb F_{19}\) with absent \(\{7,9\}\), the long order is \(f=6\). Reading \(G_1\) gives order-three resonance and exactly \(6\cdot19=114\) roots; reading \(G_3\) raises the visible resonance requirement to order nine and needs \(7\cdot19=133\). The comparison changes no base field and no missing index.
