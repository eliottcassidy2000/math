# Reciprocal Möbius pairs and a six-flip obstruction at 101921

## Exact no-go for the published predecessor

**FINITE-EXACT.** The published 115-vertex board at \(713435=7\cdot101921-12\) cannot reach **any** tournament of height \(713447=7\cdot101921\) having an order-seven automorphism in at most six arc reversals. This already fails before specifying the five marks or a pentagon gain. This is a test of the actual predecessor in [EXAMPLE101921.md](../paley21_quintic_ports_20261203/EXAMPLE101921.md), not a test obtained by choosing a labeling for the symmetric target. The [15-site symmetric terminal](../paley21_quintic_ports_20261203/PALEY.md) remains valid separately, and the original six-flip nonsymmetric repair remains valid.

The published witness is a 16-vertex core followed by a 99-vertex transitive suffix. At this target any order-seven automorphism has exactly one moving orbit by the existing [two-orbit threshold](../paley21_quintic_ports_20261203/PALEY.md). Its seven vertices must be a module and must induce a carousel: a Paley module extends the larger group and would force divisibility by 21.

For any candidate seven-set \(S\), its necessary arc changes number at least
\[
 \frac12\sum_{v\in S}|d^+_S(v)-3|
 +\sum_{x\notin S}\min\bigl(d^+_S(x),7-d^+_S(x)\bigr).
\]
The first term is the number needed to balance internal degrees, because one reversal changes two degrees by one. The second is the minimum needed to make each external contact uniform. The two types of arc do not overlap.

- **Suffix-only:** on a transitive seven-set the degree term is six. No reversals outside that seven-set remain, so the full count is a multiple of the unchanged core count 713435 and cannot equal 713447.
- **Mixed:** if \(r\) of the seven sites are in the core, each unused suffix vertex before the last selected suffix vertex sees a core site and that last site oppositely. There can be at most six such unused vertices, so only the first \(13-r\) suffix sites need testing. The lower bound eliminates every mixed mask.
- **Core-only:** exactly ten seven-sets survive the lower bound. Enumerate all carousel layouts by fixing one cyclic origin and permuting the other six sites, and both uniform orientations to each exterior vertex, charging their exact Hamming costs. There are **14 labeled module completions** within budget, only **two** costing five; all the rest cost six. Without an additional flip the only possible counts are \(74375,84175,1291031\). For the last reversal, exterior core pairs can be evaluated by subset DP. A suffix pair changes the multiplicative suffix factor to \(1+2^{j-i-1}\) at distance \(j-i\). For an exterior core root \(a\) and a suffix vertex at zero-based position \(i\), the one-return-arc formula gives \(h+2^iR_a-\mathbf1_{i=0}e_a\). It counts all remaining possibilities, even edits involving labels not used for the original repair. The closest count in this branch is \(714875\), still \(1428\) high.

The checker [old_start.js](old_start.js) reconstructs both literal core counts from the two packets, enumerates the masks, and replays all of the above terminal counts. An unrestricted replacement predecessor is a different question. An arbitrary-prime lift requiring \(C_7\) at the target is impossible already: the existing computation proves rigidity at \(7\cdot2713\); even on the Fibonacci split lane, the first split prime 211 is below the all-order minimum 593 for an order-seven endpoint. No rigidity conclusion for all shapes at 101921 follows from our source-bound obstruction.

**Separate backward search on the published symmetric 15-site terminal.** Adjoin 100 ordered suffix vertices, so original marks \((4,52,57,91,102)\) can be assigned with core vertex 14 (the unique internal degree-one vertex) having rank 102. The terminal has 315 directed pentagons through that mark. Reserve one flip for swapping suffix ranks 4 and 3. Exhaust all sets of 3, 4 or 5 core reversals among the eight fixed sites and at most two selected orbit sites. The selected pair can be \(0,r\), \(r=1,2,3\), up to rotation and exchange of its names. For each \(r\), 505,485 candidates retain internal outdegree one at site 14. Requiring precursor pentagon count 314 and path count 713435 leaves **none**, in all three tests. The filter enumerates actual ordered 5-cycles and computes \(H\) by independent subset DP. This addresses replacement precursors in the stated flip corridor, not flips involving three or more distinct rotating sites, different mark placement, or extra suffix/core contacts. Compile [symmetric_backward.cpp](symmetric_backward.cpp) with C++17 and run with each argument 1,2,3.

## An exact reciprocal sign, before inserting the norm weights

Let \(b(n)\) and the positive kernel \(\Theta\) have the definitions in [MOBIUS.md](../paley21_quintic_ports_20261203/MOBIUS.md). At \(p\ne5\), the coefficients \(b(p^j)\) are the coefficients of \(B_p(z)=\det(1-z\rho(\mathrm{Frob}_p))\), \(\rho\) the four-dimensional augmentation of the affine quintic. Here is the entire local list:
\[
\begin{array}{c|c}
p\equiv1(5)\text{ split}&(1-z)^4\\
p\equiv1(5)\text{ nonsplit}&1+z+z^2+z^3+z^4\\
p\equiv4(5)&(1-z^2)^2\\
p\equiv2,3(5)&1-z^4 .
\end{array}
\]
These come from the identity, five-cycle, two transpositions, and four-cycle on the five roots. In particular \(z^4 B_p(1/z)=(p/5)B_p(z)\). Thus for every squarefree \(r\) prime to 5, \(d\mid r^4\), and \((k,r)=1\),
\[
 b(kr^4/d)= (r/5)\,b(kd).
\]
This sign is the determinant of the prime permutation, the quadratic quotient of the same quintic ray action. Merely relabeling the four nontrivial fifth characters at fixed norms leaves the actual rational coefficient unchanged and gives no negative partner. The reciprocal involution does give a negative partner when \((r/5)=-1\); for example \(b(13^4)=-1,\ b(14^4)=1\). With a fixed external norm \(e\), this pairs the coefficient products \(b(kd)b(e)\) with their negatives, provided both norms are present and neither lies on the excluded diagonal. It is exact on that restricted fibre, not an involution of the entire truncated unequal-norm sum.

There is also an exact kernel symmetry. Put \(\Phi(t)=\sqrt t\,\Theta(t)\). Its self-duality gives \(\Phi(t)=\Phi(1/t)\). The two norms \(D=kd,D'=kr^4/d\) are reflected about \(X=kr^2\) in log norm; \(13^4,14^4\) meet at \(X=33124\). For the *symmetrized* weight \(\Phi\) the odd fibre cancels exactly, including in an unequal-norm product with any fixed \(e\) outside the two partners. Inside any reflection-stable fibre the unequal-norm sum for this modified weight is exactly minus one-half of its diagonal, by squaring its zero signed total. For the actual weight \(w_X(D)=(\log D)\Theta(D/X)\) the uncanceled difference is explicit. With \(D=Xe^v\) it is
\[
 w_X(D)-w_X(D')=
 2\Phi(e^v)\big[v\cosh(v/2)-(\log X)\sinh(v/2)\big].
\]
For close reflected pairs this gives a saving proportional to \(|v|\) relative to the individual log-scale weights. In general the factor is not small, the rational cutoff \(J_X\) may omit one partner, and the outside coefficient need not have the needed radical. Even radical fibres have equal signs, not opposite signs. No square-root bound for the true unequal-norm sum follows.

## No universal exact term-by-term cancellation without changing the weight

For distinct unordered pairs \(\{d,e\}\ne\{d',e'\}\) with all norms greater than one, the actual weight products \(w_X(d)w_X(e)\) and \(w_X(d')w_X(e')\) are not proportional on any open interval in \(X>0\). To see this, vary \(X\), using real analyticity of the completed Bessel sum. As \(X\downarrow0\), the first term \(a(1)=1\) dominates the remaining terms exponentially. The standard [Bessel asymptotic](https://dlmf.nist.gov/10.40) gives, with \(Y=X^{-1/2}\) and nonzero constant \(C_{d,e}\),
\[
 w_X(d)w_X(e)=C_{d,e}Y^{-1}e^{-c(\sqrt d+\sqrt e)Y}
 \left(1-\frac{1/\sqrt d+1/\sqrt e}{8cY}+O_{d,e}(Y^{-2})\right).
\]
If the products were proportional, both their exponential rate and their first normalized correction would agree. The sum of the roots and the sum of their reciprocals determine their product, hence the unordered pair. This rules out a fixed exact pairwise cancellation uniform in the cutoff under the genuine weights. It does not rule out cutoff-dependent or many-term cancellation. The live target is to exploit the explicit reciprocal defect on enough of the remaining window, or bound its net contribution by another method; the [fifth-power equivalent bound](../paley21_quintic_ports_20261203/MOBIUS.md) is open.
