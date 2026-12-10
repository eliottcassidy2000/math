# The surjective 3-adic cube charts have four exact energies

The [Petersen cube supports](https://github.com/eliottcassidy2000/math/commit/fbdc79bb5a32c6ffe289e41a08d2d6b1e4f5d77d) distinguish onto from Haar. Combining the local valuation classification with the [wild exact renewal](https://github.com/eliottcassidy2000/math/commit/d8b1015a8f907f619710e76e852af82c526109c4) quantifies the difference. For independent Haar inputs in \(\mathbb Z_3\) and onto cubic triples, the squared \(L^2\) norm of the output density \(f\) is respectively
\[
 \begin{array}{c|c|c}
 \text{valuations or unit representatives}&\int f^2 & \text{density increase per leading block of three zero trits}\\\hline
 (0,1,2)&1&0\\
 (0,0,1)&14/13&2/3\\
 (1,1,4)\ \text{all units}&46/39&2/3\\
 (1,1,2)\ \text{all units}&49/39&4/3
 \end{array}
\]
Here the all-unit representatives are coefficient classes modulo 9 up to sign and common multiplication by an invertible scalar. In the last two rows the first two coefficients belong to the same class and the last one to a different class. Thus even non-Haar charts with the same support and the same spike slope need not have the same signed Fourier energy: the signed nonconstant energy is \(\int f^2-1\) by Parseval. In particular it distinguishes all four chart types in this table.

## A single exact recurrence

On a fixed unit input digit \(\varepsilon=\pm1\bmod3\), cubing sends normalized Haar measure to uniform measure on \(\varepsilon+9\mathbb Z_3\); this follows by writing the input as \(\varepsilon+3u\), then dividing the deviation of the cube by 9, a bijection in \(u\) with unit derivative. When all three inputs are divisible by 3, an event of mass \(1/27\), rescaling amounts to multiplying the original output by 27. Let \(g\) be the **unnormalized** output density of the complementary event. Then on \(\mathbb Z_3\),
\[
 f(t)=g(t)+\mathbf 1_{27\mid t} f(t/27).
\]
Indeed the two factors of 27 (probability cost and measure scaling) cancel. Iterating until a nonzero trit is seen gives the density for every \(t\ne0\); equivalently, sum the absolutely continuous components by the first scale with a unit input, an event occurring almost surely. If \(g=a\) on \(27\mathbb Z_3\), then
\[
 f(27^k u)=ka+f(u)\quad (27\nmid u),\qquad
 \|f\|_2^2=\frac{\|g\|_2^2+2a/27}{1-1/27}.
\]
The identity follows from the recurrence with \(\int f=1\); finiteness of \(\|f\|_2\) follows from the geometric shell probabilities and linear growth in \(k\).

## Exact finite histograms

* \((0,1,2)\): cubing sees a native leading trit at valuations \(0,1,2\bmod3\), so the three disjoint progressions of leading pivots give Haar. Equivalently, in the first marked block let \(j\in\{0,1,2\}\) be the smallest index with a unit input. The target shell \(v_3(t)=j\) has the first nonzero trit supplied by that index and all higher trits uniform after integrating the immediately following pivot. One can also see this from the primitive-character recursion below. Here \(g=1_{\mathbb Z_3\setminus27\mathbb Z_3}\).
* \((0,0,1)\): write the last coefficient as \(3c\). When either valuation-zero rail is a unit, the sum is uniform once its mod-9 residue is fixed. The last rail's first trit mixes the three mod-9 lifts of every mod-3 digit equally. The \(3\times3\) grid of first digits has three pairs for each mod-3 sum; removing the all-zero pair leaves two pairs for zero. Thus this part of \(g\) is 1 on units and \(2/3\) on nonunits. When both valuation-zero rails are nonunits and the final rail is a unit, it contributes density 1 on each of the two mod-27 cells \(\pm3c\), and zero elsewhere. Hence \(\|g\|_2^2=80/81\), \(a=2/3\).
* All units: write the first two residues as 1 and the third as \(c=2\) or \(4\), after scaling and changing input signs. Let \(N_j\) count nonzero triples \((u,v,w)\in\{-1,0,1\}^3\) with \(u+v+cw\equiv j\bmod9\). The integer arrays in residue order are
  \[
  \begin{split}
  c=2:\;&(4,4,4,2,1,1,2,4,4),\\
  c=4:\;&(2,2,2,3,5,5,3,2,2).
  \end{split}
  \]
  In each tuple at least one unit rail makes the whole output uniform on that mod-9 cell, even after adding the other outputs. So \(g=N_j/3\) on cell \(j\), and \(\|g\|_2^2=\sum N_j^2/81\). The sums of squares are 90 and 88, respectively.

The short character check for \((0,1,2)\) is that the Fourier transform of a unit-coefficient cube vanishes at every positive conductor \(n\equiv1\bmod3\): it vanishes at conductor 1, and for \(n\ge3\) the unit inputs have zero integral by a shift of \(3^{n-2}\) (use the mod-9 unit disk directly at \(n=3\)); the nonunits give \(1/3\) times the transform at \(n-3\), interpreting nonpositive conductors as trivial. One of the three shifted rails therefore kills every nontrivial character.

Finally for any non-Haar row, if \(t>\|g\|_\infty\) then Haar measure of \(\{f>t\}\) equals \(1/27\) times the Haar measure of \(\{f>t-a\}\). The exponential moment \(\int e^{sf}\) is finite precisely when \(s<(\log27)/a\). The all-unit \(1,1,2\) chart therefore has a genuine density spike with half the exponential-tail exponent of the other non-Haar charts. All have exactly the same local support. This is the local-law distinction only; it is not a statement about global integer hits.
