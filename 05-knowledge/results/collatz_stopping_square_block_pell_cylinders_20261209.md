# Collatz first descent on the square-block Pell families

2026-12-09. **PROVED:** complete positive classification at length ratio \(3:1\); first entry and seam have stopping time at most two along both Pell families; an exact dyadic parametrization and stopping-time law for the right endpoints, including arbitrarily long **finite** stopping times. This does not prove total stopping at 1 or universal Collatz.

**Inheritance.** The [square-block discriminant and planar chart](trefoil_winding_square_blocks_planar_metric_pell_20261209.md) supply the actual balances. The [Collatz-27 cylinders](chanpak_lrc_two_edit_ports_20261123/FILLER-COLLATZ-27.md) supply the dyadic word viewpoint; [modular center and Pell birth ports](modular_centers_collatz_pell_20261111/PROOFS.md) distinguish a literal edge decoder from a mere congruence; the [atomic rank boundary](collatz_atomic_rank_interface_20261011.md) distinguishes episode termination from reaching the genuine root. The [planar pentagon and 27](pentagon_jacobian_collatz27_divisor_exchange_20261208/README.md) keep determinant from being confused with marked contact, just as the norm below must not be confused with preservation of a stopping clock. Compare the concurrent [Zsigmondy cycle sieve](collatz_stopping_zsigmondy_cycle_sieve_20261209/). Here the board is norm, positivity, marked endpoint, dyadic prefix, real descent.

## 1. A complete \(3:1\) classification

Use the shortcut Collatz map \(T(n)=n/2\) for even \(n\), \((3n+1)/2\) for odd \(n\), and \(\sigma(n)=\min\{j\ge1:T^j(n)<n\}\), with infinity allowed. This is **first descent**, not first arrival at 1.

For lengths \(3h,h\) the square-block equation is \(3y^2-23h^2=1\), and the seam and first entry are \(m=(5h+y-1)/2\), \(a=(y-h+1)/2\). This is the preceding discriminant with \(V=hy\); in an integral block \(y=2x-5h\) is integral. The negative root gives \(a\le0\), since \(|y|>h\) and \(h\ge1\). The norm also makes \(h,y\) opposite parity. Put \(X=3y\), \(\alpha_0=108+13\sqrt{69}\), \(U=7775+936\sqrt{69}=\alpha_0^2/3\). All positive blocks at this ratio are precisely
\[
 X_j+h_j\sqrt{69}=\alpha_0 U^j,\qquad j\ge0.
\]
To see completeness, multiply any positive norm-three element \(X+h\sqrt{69}\) by the unique integral power of \(U\) placing its real value in \([3/\alpha_0,\alpha_0)\). Its conjugate is 3 divided by that value, so the new \(|h|\le13\). The norm forces \(3\mid X\), odd \(h\), and \(3\nmid h\). For \(|h|=1,5,7,11,13\), \((1+23h^2)/3=8,192,376,928,1296\); only the last is a square. The allowed representative is therefore \(108-13\sqrt{69}=\alpha_0/U\). Positive \(h\) requires real value \(>\sqrt3\), leaving exactly the asserted half-orbit. Positivity and integrality of both blocks follow from the seam formula and norm.

## 2. One dyadic calculation serves both length ratios

For winding use \(L=51k,R=25k\) and \(Z^2-14287893 k^2=507\) from the same discriminant, with seed \((Z,k)=(3780,1)\). Set
\[
 W=4929988755837055480207382819490242399
   +1304252969410487806878417946777080\sqrt{14287893}.
\]
Its norm is one by integer multiplication. Then \((Z_j,k_j)\) are obtained by multiplying the seed by \(W^j\), and \(m=(4839 k_j+Z_j-39)/78\). Indeed the two coefficients of \(W\) reduce to \(53,0\bmod78\). The seam numerator remains zero modulo 78, since the unshifted numerator starts at 39 modulo 78, fixed by multiplication by 53. The first entry \(m-51k+1\) is positive since \(4839/78>51\), and \(k,Z\) remain positive and increase. No claim is made that this is every winding-ratio block.

Write either solution as \(X_j+H_j\sqrt d\), using \(X=3y,H=h,d=69\) for trefoil and \(X=Z,H=k,d=14287893\) for winding. Denote the corresponding unit by \(Q\). For each, \(v_2(X_0)=2\), \(H_0\) is odd, and \(Q^2=A+B\sqrt d\) with \(v_2(A-1)=7,\ v_2(B)=4\). These valuations also follow from \(v_2\) of the unit's second coefficient being 3 and from the norm-one identity for its square. Repeated squaring gives, for every \(r\ge0\),
\[
 v_2([Q^{2^{r+1}}]_{\sqrt d})=r+4,\qquad
 v_2([Q^{2^{r+1}}]_1-1)=2r+7.
\]
Taking an odd power does not change these valuations: the odd-power binomial expansion preserves the leading valuation of the second coefficient, and the first coefficient follows from the norm and its congruence to 1 modulo 4. Inversion changes only the sign of the second coefficient. Thus on either fixed parity of the exponent, for a nonzero difference \(t-s\),
\[
 v_2(X_{2t+e}-X_{2s+e})=4+v_2(t-s),\qquad
 v_2(H_{2t+e}-H_{2s+e})=6+v_2(t-s),\quad e=0,1.
\]
In fact \(v_2(X)=2\) and \(H\) stays odd on both suborbits, including at the odd seed by direct reduction. In each coordinate the two terms in the matrix difference have unequal valuations, so there is no cancellation.

All four marked readings \(a,m,b=m+1,z=m+R\) are affine forms in \(X,H\), with coefficient of \(X\) an odd 2-adic unit divided by 2 and coefficient of \(H\) of valuation at least \(-1\). It follows site by site that
\[
 v_2(f_{2t+e}-f_{2s+e})=3+v_2(t-s).
\]
In particular, modulo \(2^j\), \(t\bmod2^{j-3}\) bijects onto the indicated residue class modulo 8, for every \(j\ge3\). Successive one-bit lifting finds the unique exponent residue, with modular Pell powering only. This is an exact isometry after rescaling the 2-adic metric, not a Euclidean contact transfer.

| family / exponent \(j\) | \(a\bmod8\) | \(m\bmod8\) | \(b\bmod8\) | \(z\bmod8\) |
|---|---:|---:|---:|---:|
| trefoil even | 4 | 2 | 3 | 7 |
| trefoil odd | 1 | 1 | 2 | 4 |
| winding even | 4 | 6 | 7 | 7 |
| winding odd | 1 | 5 | 6 | 4 |

The even rows are the original seeds. The odd rows come from one multiplication modulo 48 for the trefoil coordinates \((X,h)\), or modulo 624 for winding \((Z,k)\). Positive even inputs descend immediately; \(n>1\) with \(n\equiv1\bmod4\) has \(T^2(n)=(3n+1)/4<n\). Thus the seam and first entry always descend in at most two steps (on the **entire** positive \(3:1\) family). On an odd-exponent block the two right marks also descend immediately. A norm-preserving unit action does not carry these first-descent labels unchanged from one block to the next.

## 3. Full local clock on each marked dyadic orbit; no bounded right-end clock

A binary word \(w\) of length \(\ell\) specifies exactly one input residue modulo \(2^\ell\): for a fixed length-\(i\) word, adding \(2^i\) to the input toggles the next parity, since the corresponding affine iterate changes by an odd number. Each prefix with \(r_i\) odd steps has
\[
 T^i(n)=\frac{3^{r_i}n+C_i}{2^i},\qquad 0\le C_i\le 3^i-2^i.
\]
The bounds follow branchwise or from \(T(n)+1\le 3(n+1)/2\). In any fixed word cylinder, for \(n>3^\ell\) true first descent through \(\ell\) agrees exactly with first crossing \(3^{r_i}<2^i\). A positive prefix slope cannot give descent; a negative one has integer numerator gap at least one and the displayed shift bound suffices. This is the classical coefficient stopping principle of [Terras, 1976](https://matwbn.icm.edu.pl/ksiazki/aa/aa30/aa3034.pdf), applied here on an exponentially sparse, certified family.

Consequently the limiting proportion along each marked suborbit with \(\sigma>\ell\) is, for \(\ell\ge3\),
\[
 2^{-(\ell-3)}
 \#\{w:\ |w|=\ell,\ \text{the first three parities are fixed by the table},
            \ 3^{r_i}>2^i\ (1\le i\le\ell)\}.
\]
Subtract consecutive tails to obtain the first-descent mass function. For any fixed \(\ell\) the condition is exactly a finite union of exponent classes after a finite initial segment. The tails tend to zero exponentially: with \(\gamma=\log_3 2>1/2\), survival requires at least \(\gamma\ell\) odds, and the fair-bit Chernoff bound, multiplied by at most 8 for conditioning on three bits, is \(8\exp(-\ell D(\gamma\|1/2))\), where \(D\) is binary relative entropy. In particular \(\sigma=\infty\) has exponent density zero, without assuming it is empty.

For each of the three marks with residue 7 in even-exponent rows and each \(r\ge3\), let \(\ell=\lfloor r\log_2 3\rfloor+1\). The word \(1^r0^{\ell-r}\) is realized in one class of \(t\bmod 2^{\ell-3}\). Its coefficient stays above 1 until step \(\ell\), then falls below 1. Thus **infinitely many actual positive balanced blocks attain first stopping time exactly \(\ell\) at that mark**. In fact these are exactly the positive-density finite stopping times on each of these three suborbits: any first coefficient crossing must be on a zero, so \(2^{\ell-1}<3^r<2^\ell\) for its final odd count \(r\ge3\). No assertion is made about a finite small-input exception at a time with zero density.

One can also select \(n\equiv -1\bmod 2^r\) on the same mark using \(t\) in \([2^{r-3},2^{r-2})\). Then the first \(r\) steps are odd, with \(T^i(n)=(3/2)^i(n+1)-1>n\) for \(1\le i\le r\). As \(\log n=\Theta(t)\) on either rail, the delay is at least \(\log_2\log n-O(1)\) on this explicit subsequence. The stronger finite-time construction above avoids mistaking these growing-prefix witnesses for a divergent positive orbit.

### Two winding marks: identical marginal, incompatible long odd prefixes

At an even exponent the right entry and right endpoint both run uniformly over 7 modulo 8, but their difference is \(25k-1\equiv24\bmod64\), since \(k\equiv1\bmod64\). Exactly one of these two inputs is \(-1\bmod16\); the other has initial odd run exactly 3. Thus each can start with arbitrarily many odd steps, but they cannot do so **simultaneously** (not even four each). For a joint finite first-descent test, run both parity-prefix tests on the *same* \(t\bmod2^{\ell-3}\); multiplying marginal probabilities would erase the common parameter. This sharp exclusion is about all-odd prefixes, not general simultaneous first-descent delays. As a small exact illustration, the first several numbers of jointly surviving classes at depths \(\ell=3,\ldots,12\) are \(1,2,2,4,5,6,12,15,30,45\): retain both lifts of each surviving class, and remove a lift at depth \(\ell\) if either coefficient \(3^{r_\ell}/2^\ell<1\). No simultaneous-delay cutoff follows.

## 4. What a universal stopping proof still needs

The first-descent induction for Collatz would require a genuine finite stopping certificate for every positive \(n>1\), or a well-founded reduction of the unhandled \(n\) to such certificates. A descent of a marked entry does not land on a smaller square-block state by any map proved here. The new cylinder result covers every finite parity prefix with the selected seed bits even among actual, positive balances; it does not turn density one into every point. The nested all-odd cylinders on any \(7\bmod8\) mark meet at the 2-adic value \(-1\), not at a positive endpoint. This exhibits exactly how a determinant-preserving, locally complete parametrization can have arbitrarily long finite witnesses without providing an integer counterexample or a universal stopping proof. The quantitative residue and positivity information are retained; the missing ingredient is global control of the individual integer itinerary.
