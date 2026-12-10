# Arbitrary odd factors up to exp(c√L) mix with the linear binary phase

December 10, 2026. Removes the \(\operatorname{ord}_q(2)\) assumption in the [growing-odd-phase theorem](https://github.com/eliottcassidy2000/math/commit/99b00874b2ec0927a7c0212b03d293cbe74bb710) on a substantial range. The new low-frequency device is an **odd Fourier transform on jointly mixed forward and reverse summaries**, not an equal-register rare menu.

There is an absolute \(c_0>0\) with the following property. Fix arbitrary word ends, leaving \(L\) consecutive fair middle bits of a one-outlier word. Let \(q\le\exp(c_0\sqrt L)\) be **any odd integer**. Then for fixed \(\epsilon>0\), \(H\bmod 2^kq\) has total variation \(O_\epsilon(e^{-c_\epsilon\sqrt L})\) from uniform on its odd residues when \(k\le(1/2-\epsilon)L\). When \(k\le(1/3-\epsilon)L\) it has relative probability \(1+O_\epsilon(e^{-c_\epsilon\sqrt L})\) at every odd residue. There is no assumption about how rapidly doubling cycles modulo q.

## Two-way odd summaries mix in a polylogarithmic block

Fix an odd \(m\ge3\). For a uniformly random free block of \(\ell\) bits, take
\[
 S^-=\sum_i 2^{-i}x_i,\qquad S^+=\sum_i 2^i x_i \pmod m
\]
using their global positions i. The span of the vectors \((2^{-i},2^i)\) is the same subgroup \(G\subseteq(\mathbb Z/m)^2\) for any pair of consecutive positions, since these vectors satisfy \(2v_{i+2}-5v_{i+1}+2v_i=0\) and 2 is invertible. Each coordinate projection of G is surjective and its index is \(g=\gcd(m,3)\): a two-column determinant is \(3/2\), and elementary operations reduce the two-column matrix to diagonal entries 1 and \(3/2\). Thus the conditional law of either coordinate given the other under uniform G is uniform on a set of size \(m/g\).

For \(\ell\ge C(\log(m+2))^2\) the actual pair distribution has relative probabilities in \([9/10,11/10]\) compared with uniform G. To prove this, take a character nontrivial on G, and write \(w_i\) for its centered integer phase numerator on \(v_i\), modulo m. In any \(R=\lceil C_1\log_2(m+2)\rceil\) consecutive positions, some \(|w_i|\ge m/20\). Otherwise \(2w_{i+2}-5w_{i+1}+2w_i=0\) holds in the integers, since its absolute value is below m and it vanishes modulo m. Its real solutions are \(A2^i+B2^{-i}\). Bounded residues at both ends of the run force the two central residues to have size \(O(m2^{-R/2})<1\), by solving for A and B from the end values. They are integers and both zero. The recurrence modulo m then makes the character vanish on two consecutive generators of G, a contradiction. Thus each such run contributes at most \(\cos(\pi/20)<1\) to the Fourier product. Summing all at most \(m^2\) nontrivial coefficients proves the relative estimate at the asserted length. It follows that, even after fixing one summary, the other summary has point probabilities at most \(4/m\), uniformly.

## Use alternating blocks for the low binary orders

Use \(Y=(H-1)/2\), and split a Fourier character into effective dyadic order \(2^j\) and effective odd order \(m\mid q\). Here the odd numerator reduced modulo m is coprime to m. For \(j<J(m)=\lceil32\log_2(m+2)\rceil\) and \(m\ge256\), select \(2r\) free blocks of the preceding length, arranged as
\[
       A_1,\ B_1,\ A_2,\ B_2,\ldots,A_r,\ B_r ,
\]
with \(j+1\) conditioned bits between consecutive blocks. Condition all outside bits. The dyadic character now has no cross-block terms, since distance at least \(j+2\) in the [transitive cut expression](https://github.com/eliottcassidy2000/math/commit/1adc0e97f405ad6815f5aafc5cad50112900ac6d) gives coefficient zero modulo \(2^j\).

For the odd component, the cross contribution between an earlier block X and later block Z is \(-S_X^- S_Z^+/4\) in the quadratic exponent; all linear terms can be absorbed into their own sides. Group the A blocks against the B blocks, and additionally fix \(S_{A_i}^+\) and \(S_{B_i}^-\) for all i. A B-before-A term is now constant; the remaining A-before-B bilinear part has matrix \((\mathbf1_{i\le l})_{i,l=1}^r\) on the variables \(S^-_{A_i}\) and \(S^+_{B_l}\). It is triangular and invertible modulo m. The phases within each side can be arbitrary (they include the surviving interblock odd terms and all dyadic terms).

After fixing the summaries, those vectors on each side are independent across their blocks and each coordinate has probability at most \(4/m\). Thus their densities relative to uniform \((\mathbb Z/m)^r\) are at most \(4^r\). Moving these densities into the two normalized \(L^2\) amplitudes costs at most \(4^{r/2}\) on each side. The triangular mixed transform is a Fourier transform on \(m^r\) points up to a permutation, with norm \(m^{-r/2}\). The conditional character is therefore at most
\[
                    (4/\sqrt m)^r\le m^{-r/4}.
\]
This proof still works if some of the within-side phases are known only through conditional expectations bounded by one. For \(m<256\), the low j range is finite and the [fixed-modulus menus](https://github.com/eliottcassidy2000/math/commit/2d2fac13b24ad25623e9e1561cf077f680aaa560) provide exponential decay with one common constant.

Since \(\ell+j+1=O((\log(m+2))^2)\), one can take \(r\gg L/(\log(m+2))^2\) throughout \(m\le\exp(c_0\sqrt L)\) if \(c_0\) is sufficiently small. The per-character gain is \(\exp(-c L/\log(m+2))\). There are at most \(q\,2^{J(q)}\) low-order characters in total. Taking \(c_0\) smaller if needed makes their absolute Fourier mass \(O(e^{-c'\sqrt L})\), since \(\log q=O(c_0\sqrt L)\).

## Middle and high orders already have enough margin

For \(J(m)\le j\le L/12\), the [full Fourier block bound](one_outlier_growing_odd_part_mixed_phase_20261210.md) gives \(m^{2b} D^{-(b-1)/2}\) per character, with \(D=2^{j-1}\), \(b=\lfloor L/(j+1)\rfloor\). Its proof uses the summaries modulo the **effective** m for that character only. As \(\log_2 m\le(j-1)/30\), even the sum over the \(D\) dyadic frequencies is exponentially small in L. The extra factor q for all odd characters is only \(\exp(O(\sqrt L))\).

For \(j>L/12\), use the [partial terminal Fourier block](https://github.com/eliottcassidy2000/math/commit/78c3e995437c27cf19052a7d9f4aa6f610aba14d): two full blocks for total variation or three for relative error. A terminal interior of \(\gg_\epsilon L\) bits wins exponentially; the odd-summary factors are only fixed powers of q and therefore remain \(\exp(O(\sqrt L))\). Inversion or Parseval completes the claimed mixed bounds.

Pinning the endpoint bins as in the [short-interval law](https://github.com/eliottcassidy2000/math/commit/7214f9e3930871a01e4a6d0f5649854593b099) also lets its odd factor be arbitrary up to \(\exp(c_\lambda\sqrt{\log Y})\) for fixed interval exponent \(\lambda<1/2\), with \(c_\lambda>0\) small. The count is still weighted by presentations. The extra range removes doubling order as a possible obstruction at this precision, without claiming every exact H.
