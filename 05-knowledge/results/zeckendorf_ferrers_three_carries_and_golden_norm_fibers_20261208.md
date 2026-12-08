# Zeckendorf–Ferrers triples: three carry chambers and a prime-factor theorem for the golden norm

This recovery starts at the [May summand graph and its scope correction](../../07-reflections/summand-graph-fermat-zeckendorf.md), the [September arithmetic braids](arithmetic_braids_20260917_summand.md), the [November typed triple atlas](triple_reentry_interfaces_20261103/TRIPLE_ATLAS.md), and the [canonical ABC Ferrers cursor](colored_ferrers_recursion_20261203/WORD.md). It combines those with the [Ford/Farey companion](ford_farey_ferrers_harmonic_eleven_20261208.md), [7/21/63 and ternary kernel strips](zeckendorf_ferrers_ternary_double_carry_20261208/README.md), [the 9–16–25 carry](9_16_25_braid_zeckendorf_ghost_cycles_euler_density_20261208.md) and [the new 385/Pythagorean rail](385_49_11_complete_dyadic_triangle_and_projective_sequence_atlas_20261208.md). It does not identify the three cursor colors with the three carry chambers below. For the underlying normalization algorithms, see [Ahlbach, Usatine, Frougny and Pippenger](https://arxiv.org/abs/1207.4497).

## 1. The exact carry triangle and its fourth state

Let \(\varphi=(1+\sqrt5)/2\), \(\alpha=1/\varphi\). Write \(n=\sum_{i\in Z(n)}F_i\) with the nonadjacent Zeckendorf indices \(i\ge2\). Read each Ferrers rope of width \(F_i\) also at one level below, so \(B(n)=\sum_{i\in Z(n)}F_{i-1}\). As in the Ford note,
\[
B(n)=\lfloor\alpha(n+1)\rfloor,\qquad
e(n)=B(n)-\alpha n=\sum_{i\in Z(n)}(-1)^i\alpha^i,\qquad
-\alpha^2<e(n)<\alpha.
\]
Indeed the two endpoint bounds come from summing the full odd and even geometric tails. Thus the integer companion is the unique integer in the centered golden window.

Set \(t_n=\{\alpha(n+1)\}\). The companion defect on any summand triangle \(x,y,x+y\) is exactly
\[
c(x,y)=B(x+y)-B(x)-B(y)=\lfloor t_x+t_y-\alpha\rfloor.
\]
The two cuts \(t_x+t_y=\alpha\) and \(t_x+t_y=1+\alpha\) divide the phase square into negative, neutral and positive carry chambers. Their areas are \(\alpha^2/2,\ 1-(\alpha^2+\alpha^4)/2,\ \alpha^4/2\), and the two end areas have golden ratio of weights \(\varphi^2\). These are densities for independently sampled \(x,y\) in expanding integer boxes, not just continuous areas. In fact **all three occur with these same conditional densities in every fixed pair of residue boxes for \((x,B(x))\) and \((y,B(y))\) modulo any \(m\)**. Fixing \(x\equiv r\bmod m\), write \(x=r+mk\). The residue \(B(x)\bmod m\) is the integer part of \(m\{\alpha k+\alpha(r+1)/m\}\) and \(t_x\) is its remaining fractional part. Irrational rotation makes them jointly uniform. The product of the independent sampling boxes gives the two-dimensional claim. This proves no finite residue table of both readings can tell which carry will occur.

The carry is a cocycle:
\[
c(x,y)+c(x+y,z)=c(y,z)+c(x,y+z).
\]
For three input ropes the net carry is \(\lfloor t_x+t_y+t_z-2\alpha\rfloor\), giving exactly **four** possible values \(-2,-1,0,1\), all in open nonempty chambers. For example \((4,4,12),(1,1,1),(1,1,2),(2,2,2)\) realize them in that order. The new \(-2\) state is invisible in a single binary join and here requires two consecutive negative carries. For \(k\ge2\) inputs the same formula gives \(k+1\) states, by replacing \(2\alpha\) with \((k-1)\alpha\). This makes a precise three-plus-one mechanism rather than declaring the fourth state a universal extra vertex.

Two limits matter. The ABC cursor describes which local normalization operation occurs and how far it propagates; the companion defect reads only the net two-width displacement. Thus \(9+16=25\) needs the Ferrers merge \(8+13\to21\), but its companion defect is **zero**: \(6+10=16\). Conversely \(2+2=4\) has defect \(+1\). In a fixed recurrence frame all deeper width readings are integer linear combinations of \((n,B(n))\), because the recurrence matrix and its inverse are integral. Thus the two-rope discrepancy is one-dimensional, \((0,c)\) at the source, transported to every lower level by the same matrix. This does not make a local tournament arc flip realize that carry.

## 2. The golden norm partitions the shift rails

Shift every chosen Fibonacci index up by one, without changing the marked run gaps. On the two widths it is the integral map
\[
A(n,B)=(n+B,n),\qquad Q(n,B)=n^2-nB-B^2,\qquad Q(Av)=-Q(v).
\]
Consequently the triple \((2n-B,\sqrt5 B,2\sqrt{|Q|})\) satisfies the signed Pythagorean identity
\[
(2n-B)^2-5B^2=4Q.
\]
This is the split quadratic geometry of the companion rows, distinct from the Euclidean right triangle in the 385 note. It explains precisely what the analogous 'legs' preserve. The shift also acts as a three-cycle on the three nonzero two-bit frames modulo 2 and fixes the zero frame.

A row is a **seed** if its smallest occupied index is 2; every positive row has a unique seed under shifting, by lowering until that mark appears. In terms of the error, seeds are exactly \(\alpha^3<e(n)<\alpha\). If \(F_2\) occurs, the worst possible remaining odd tail begins with \(F_5\) and gives \(e>\alpha^2-\alpha^4=\alpha^3\); if \(F_2\) does not occur the largest possible even tail starts at \(F_4\) and gives \(e<\alpha^3\). For a seed \(Q=-\sqrt5\,ne-e^2<0\), and \(n<|Q|/(\sqrt5\alpha^3)<2|Q|\). In particular a fixed norm admits a finite, fully bounded seed search.

### Exact prime-factor count of seeds

**Theorem.** For \(M>0\), the number of seeds with \(Q=-M\) is zero if some prime \(p\equiv2,3\bmod5\) occurs to odd exponent in \(M\). Otherwise it is
\[
\#\{\text{seeds of }-M\}
=\prod_{p\equiv1,4\ (5)}(v_p(M)+1).
\]
The factor 5 contributes one choice. This is a literal arithmetic bridge from the prime-exponent box to a collection of marked Ferrers roots; it is not an assertion about a tournament path count.

**Proof.** Work in \(\mathbf Z[\varphi]\) and represent the row by \(u=n-B\varphi\), whose norm is \(Q\). The ring is norm-Euclidean: round both rational coefficients of a quotient independently to the nearest integers, and for errors of at most \(1/2\) the absolute norm \(|a^2+ab-b^2|\le3/4\). Thus each ideal is principal. Its units are \(\pm\varphi^j\): after changing sign and multiplying by a power of \(\varphi\), a positive real unit lies in \([1,\varphi)\); if its norm is \(+1\) the integral trace is in \([2,\sqrt5)\) forcing trace 2, and if its norm is \(-1\) the trace is in \([0,1)\), forcing zero, hence a putative element with real value 1 and conjugate \(-1\), impossible.

For any ideal of index \(M\), pick a generator of norm \(-M\) (multiply by \(\varphi\) if needed), then take its first embedding negative. Multiplying by norm-one powers of \(\varphi\) places it uniquely in \((-1,-\alpha^2)\), an interval of magnitudes of ratio \(\varphi^2\); equality at the endpoints would force unit values \(-1\) or \(-\alpha^2\) of positive norm. In the coordinates \(u=n-B\varphi\), its conjugate is \(M/|u|>0\), so \(B=(\bar u-u)/\sqrt5>0\) and \(n=(\varphi\bar u+\alpha u)/\sqrt5>0\). Here \(u=-\varphi e\), so this interval is exactly the seed condition and yields the correct \(B(n)\). Conversely a seed selects precisely that ideal. The splitting of \(X^2-X-1\) modulo rational primes now counts ideals: split primes \(1,4\bmod5\) distribute each exponent between two conjugate prime ideals; inert primes \(2,3\bmod5\) contribute norm \(p^2\) per step; 5 is ramified. These claims follow from discriminant 5 and quadratic reciprocity (at 2 the polynomial is irreducible). This gives the product.

This also explains when the count is literally the divisor Ferrers box. For \(M=p^2qr\) with **all three primes split**, the 12 seeds are in bijection with the \(3\times2\times2\) exponent box after choosing one prime ideal over each rational prime. Conjugation is the three-coordinate complement; remove the two extreme orientations and ten proper addresses remain. At \(M=11^2\cdot19\cdot29=66671\) an exact Zeckendorf scan to \(2M\) gave the twelve seeds
\[
52658,58894,61457,68735,75602,79529,82990,92818,102091,114181,119150,125339.
\]
For \(p^3\) or \(p\) with split \(p\), that same count gives four or two seeds respectively. A literal inert factor can prevent the dictionary: there is no row of norm magnitude 385, since \(7\) is inert with odd exponent in 385. The row *of area* 385 still exists and lives on a different norm rail.

## 3. Which older triples are now exact, and which distinguish the models

| Older labels or viewpoint | Proven relation in this carrier | What it does not prove |
|---|---|---|
| \(13,21,34\), and \(1,3,21,55\) | Neighboring Fibonacci ropes add in both widths; their vector determinants are unimodular. Every single Fibonacci tile is on the unique norm-magnitude-one ray. | The Fibonacci/triangular coincidences do not force tournament path counts. |
| \(9,16,25\) | Merging \(8+13\) preserves companion width 16; the Gaussian braid norm is a different, positive quadratic form. | Zero companion carry is not zero normalization work. |
| \(11,49,385\) | These rows have \(Q=-5,+31,-49\) and lower to seeds \(4,30,56\). Magnitude 5 is ramified, 31 split (two seeds \(25,30\)), and 49 an inert square (one seed). | The split-norm read is not the Euclidean Pythagorean triangle \((385,1488,1537)\). |
| \(19,37,73\) | \(19\) and \(37\) have \(Q=-11\), but are different conjugate rays: the seeds are \(19\) and \(14\), and \(37\) is two index shifts above 14. The third label has \(Q=19\), not \(-11\). | The whole dyadic prime ray is not one golden norm fiber. |
| \(7,21,63\) | None of these **magnitudes** occurs as a golden norm: 7 is inert and has odd valuation. As row *areas* all three exist. | Chan–Pak misses 7 and 21 but realizes 63, so the two exclusions do not transfer. |
| \(p,p^3,p^2qr\) | Switching from rational prime factors to their two conjugate allocations gives the exact seed count above when they split. A repeated prime thickens one axis, a new prime adds an axis. | It gives no ordinary or sevenfold tournament witness for an arbitrary prime. |

The conjugation at 11 can be checked without guessing the two roots: if \(u(n)=n-B(n)\varphi\), then \(u(19)=-\varphi^{-8}\overline{u(14)}\), by multiplying out in \(\varphi^2=\varphi+1\). Here the two choices of a prime ideal over 11 are genuinely conjugate axes.

## 4. The old 55→385→2695 chain is exactly carry-free, then breaks

For an arbitrary positive scale \(m\), the deviation of the companion from scalar multiplication is
\[
B(mn)-mB(n)=\lfloor\alpha-m e(n)\rfloor.
\]
Thus multiplying a Fibonacci tile \(F_j\) by \(m\) keeps both widths in scale exactly for \(m<\varphi^{j-1}\) when \(j\) is even, and for \(m<\varphi^{j-2}\) when \(j\) is odd. These thresholds just test the two unequal boundaries of the fundamental strip. At \(55=F_{10}\), they allow multipliers 1, 7, and 49 but not 343. Consequently the marks actually travel as
\[
(55,34)\ \longmapsto\ (385,238)\ \longmapsto\ (2695,1666),
\]
and the negative norms go \(-1,-49,-2401\). Scaling once more would demand companion \(11662\), but \(B(18865)=11659\), a correction of \(-3\). The arithmetic threshold picks exactly the first two steps on the old induced sevenfold tournament tower; the tournament tower itself keeps going. The lesson is not that these classifiers are the same, but that their common finite prefix now has an exact arithmetic reason and an exact first divergence.

Together the reuse rule is concrete: keep the marked Fibonacci support for adjacency, the two-width vector for scale, and the fundamental-window correction plus any ideal tag for composition. The recurring triples are not interchangeable counting objects, but several now share reversible operations with an explicit ledger of what each one forgets.
