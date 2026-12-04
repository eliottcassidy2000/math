# Pollock: a 1.8-trillion seed and a faster quaternion form

Write \(O(u)=(2u^3+u)/3\). The new inclusive seven-term prefix is
\[
240\,006\,025\,272\,613\,953\,536\,939\,265\,403\,239\,695\,777.
\]
All integers \(N>\exp(938570)\) are covered by seven positive terms. The preceding repository bounds were approximately \(6.108\cdot10^{37}\) and \(\exp(964520)\). This is progress on both ends, not a proof across the gap. The large-height bound is an explicit refinement of [Brady's theorem](https://doi.org/10.1112/jlms/jdv061), made on top of the earlier repository estimates specified below.

## 1. Contiguous computation and lift

The [previous four-term certificate](../pollock_middle_axes_20261203/LOWER.md) reaches \(1.2\cdot10^{12}\), with no further holes above 65,285,683. I extended it by testing 75 consecutive overlapping windows of width \(8\cdot10^9\), with fourth indices restricted to 0 through 256. Every window had zero uncovered entries. [Run log](windows.txt) · [Bitset verifier](../pollock_middle_axes_20261203/window_cover.cpp).

If all residuals in \([C+1,L]\) need at most \(k\) rows, the windows after including one anchor join up through \(O(i)+L\), with \(i\) the largest index such that
\[
O(i)-O(i-1)=2i(i-1)+1\le L-C.
\]
This uses closed integer intervals, with equality meaning adjacent windows abut. Inherit small-height coverage from the earlier certificate; the successive hole ceilings are 65,285,683, 11,579 and 309. The exact integer replay gives:

| Budget | Last anchor index | New inclusive endpoint |
|---:|---:|---:|
| 5 | 948,666 | 569,180,642,907,431,086 |
| 6 | 533,470,075 | 101,213,613,799,671,446,289,702,361 |
| 7 | 7,113,846,139,736 | 240,006,025,272,613,953,536,939,265,403,239,695,777 |

In particular 17 still needs seven (it is below 19, and with at most six copies of 1 and 6 one cannot sum to 17). The unknown first height requiring eight, if any, is beyond the displayed prefix.

## 2. Improve the two existing analytic graphs

Keep the [published three-square and quaternion lemmas](https://arxiv.org/pdf/1509.04316) and the repository's [collision split and level weights](../pollock_trillion_seed_small_form_20261203/README.md), [graph prefactors and normalized product inequality](../pollock_five_adic_scale_branch_20261203/). Take \(\tau=1/24000\) as before. Replace \(\epsilon=2\cdot10^{-7}\) by \(1.6\cdot10^{-6}\) for both graphs in Brady's Lemma 10. This boosts the class-number constant, even after keeping the full \(M^{-\epsilon}\) loss; it is important to use the same epsilon on both candidates in the mixed-form selector. The prime product in that lemma exceeds \(1/9\), checked by summing a rational upper bound for its negative logarithm. The computation uses the bound \(-\log(1-1/p)\le(2p-1)/(2p(p-1))\) and for \(p\ge100000\) the contribution vanishes by monotonicity. The bound \(\pi<22/7\) gives \(C=12\epsilon/(9(22/7))\) in \(t(M)\ge CM^{1/2-\epsilon}\) for the surviving candidate.

The exact comparison prefactor for bad words is \(6VD/w_{\min}\), with \(V\) sites, \(D=2^{49}\), and \(w_{\min}\) from the old rounded comparison vector. Use its exact value instead of the common ceiling 8 million. In the third collision term, change the primewise penalty from \(29/500\) to \(293/5000\). Re-running the outward-rounded Euler factor computation gives log bound 2852 instead of 3100. Hence the third term is at most
\[
  e^{2901}(L+12)^7 M^{111/256+293/5000},\qquad L=\log M.
\]
The other two terms are unchanged. The sufficient inequality being checked is \(2b+b\sum_{j=1}^3a_j<1\), where \(b\) upper-bounds the number of bad quaternions divided by the three-square lower bound, and \(a_j\) upper-bounds \(96S_j\) divided by the same lower bound. Indeed Brady's second moment gives at least \(t(M)/(2+96S/t(M))\) distinct usable quaternions. The four positive summands are bounded by rational log enclosures followed by a truncated exponential with positive coefficients. All four upper bounds decrease above the tested \(L\). The resulting norm thresholds are:

| Quadratic form coefficients | Certified minimum \(\log M\) | Use |
|---|---:|---|
| 29, 33, 49 | 625700 | Mixed selector, \(N\equiv\pm2 \pmod5\) |
| 33, 37, 41 | 595000 | Same mixed selector; also \(N\equiv0,\pm1\pmod5\) |
| 19, 23, 31 | 350600 | New prime-scale selector below |

The [earlier mixed-form proof](../pollock_middle_axes_20261203/UPPER.md) needs no geometric change. For \(N\equiv\pm2\pmod5\) use its common singleton congruence and \(\sqrt[3]N/T\in(68,69)\), giving \(m=M/(abc)>T^2\). The two norms have different 2-adic squareclasses; apply Lemma 10 first, then the graph attached to its surviving norm. When \(\log N>938570\) both norms clear their thresholds. For the other three residues the \((33,37,41)\) construction previously used \(L=612000\); the same scale/port windows now give \(\log N>892520\). The relevant port, positivity and scale checks are replayed in selector.py; for \(\pm1\) the inherited \(5^{22}/2^{51}\) selector uses at most 13 steps, with dyadic budget far below this new threshold.

## 3. Further acceleration on almost all difficult residue classes

The new form \(19x^2+23y^2+31z^2\) has a smaller quaternion graph and enough room for the two difficult classes when a scale prime is available. The primitive quaternion
\[
R=(-95,-60,29,-9),\quad \operatorname{Nm}R=13547=19\cdot23\cdot31
\]
is perpendicular to the three lattice vectors in graph.js (recorded as doubled coordinates). Their squared norms are \(19,23,31\), with pairwise zero dots, so the volume of the spanned lattice is \(\sqrt{13547}\). They span the whole Hurwitz orthogonal lattice: the ambient covolume is \(1/2\), and the linear functional \(v\mapsto R\cdot v\) has image \(\tfrac12\mathbb Z\) by the gcd of the doubled coordinates and their half-sum. Thus the orthogonal lattice itself has covolume \(\sqrt{13547}\). The signed permutations supply 48 good classes in a graph with 15,360 vertices and 3,840 rotation orbits of directed states. The exact 100-step vector bounds the killed nonbacktracking rate with \(-\log_5 q>0.0018174\). For this single form, use \(\epsilon=2.6\cdot10^{-6}\) in the same norm estimate.

Suppose \(N\equiv\pm2\pmod5\) and there is a listed prime \(p\) where \(O(u)=N\) has a simple root modulo \(p\). Use \(T=2^k p^j\equiv N\bmod5\) with
\[
87020<N/T^3<92520 .
\]
The prime-power root permits a singleton \(u_0\in(0,16T]\) for either prescribed quotient norm \(M=1,2\bmod4\), by CRT and the bijective lifting at 2. Of \(u=u_0,u_0+16T\), at least one gives \(M\equiv\pm1\bmod5\); this uses a direct five-residue check, not an assumption on the root at \(p\). In both cases \(u\le32T\) and \(T^2<m<19^3T^2\) by expanding the octahedral cubic. Hence for \(\log N>525920\), the graph certifies a ternary representation of one of the two residuals, and all six paired indices \(aT\pm x,bT\pm y,cT\pm z\) are positive. The seventh is \(u\).

**Use a net, not one repeated ratio.** For each prime, enumerate \(p^j/2^{e_j}\in[1,16)\), where \(e_j\equiv j\log_2(p\bmod5)\pmod4\) means the discrete logarithm of \(p\bmod5\) to base 2, and choose \(e_j\) uniquely in its width-four band from the bit length of \(p^j\). Append endpoint 16 and check every neighboring ratio is less than \((92520/87020)^{1/3}\). These are exact integer comparisons. Multiplying the entire list by suitable powers of 16 and by \(2^{\log_2(N\bmod5)}\) supplies the scale of the desired residue. The exponents \(e_j\) are below 9000, so no division by 2 remains at the target height. Net sizes need at most 871 mantissas per prime. Scale existence is independent of how close a chosen single ratio would be to 1.

The 61 primes are the same as in [the earlier prime bank](https://github.com/eliottcassidy2000/math/commit/c18bc833bd9e82fe7220d05487c850c79f23e477) (also listed with the new net sizes in scale.py). Their simultaneous miss proportion is below \(10^{-29}\), by the exact CRT product, conditional on either difficult residue class. This sharpens a large-height statement on those residue classes; it is **not** a bound on exceptional integers in the unsearched interval. A finite independent bank leaves explicit CRT progressions. Its misses are all cubic irreducibilities: the polynomial \(2x^3+x-3N\) cannot have its only root multiple over a field of characteristic \(p>3\), since that would make it a triple root, impossible with its nonzero linear term. In particular primes at which its discriminant \(-4(2+243N^2)\) is nonsquare would supply a regular root. Finding a uniformly usable scale prime and proving the corresponding real scale fits are distinct problems.

## Replay

Run python3 euler.py, python3 analytic.py, python3 selector.py, node graph.js, python3 scale.py and python3 lower.py in this directory. The first certifies the improved Euler constant and the second consumes that bound. For the older large graphs replay the graph.js in the five-adic branch. To reproduce the 75 window scans rather than just verify their logged endpoints:

~~~sh
c++ -O3 -march=native -pthread ../pollock_middle_axes_20261203/window_cover.cpp -o /tmp/pollock-window
set -o pipefail
for ((a=1200000000000; a<1800000000000; a+=8000000000)); do
  /tmp/pollock-window octa "$a" "$((a+8000000000))" 256 1000000000 8 || exit
done | tee /tmp/pollock-windows.txt
python3 lower.py /tmp/pollock-windows.txt
~~~
