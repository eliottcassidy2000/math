# A Fourier chain gives relative dyadic uniformity through one quarter of the free word

2026-12-10. Extends [Gauss's three-block attachment bound](https://github.com/eliottcassidy2000/math/commit/53b87cac898fa0103a81f9eca740000765d02cb3). The same adjacent-block Fourier matrices compose along an arbitrarily long chain, rather than needing three-block windows separated by buffers. This improves **pointwise relative** uniformity: every odd class has nearly its expected count, with prescribed ends, through a full quarter of the free length.

Let \(L\) contiguous attachment bits to a transitive parent be independently fair, with all leading and trailing bits fixed arbitrarily. Let \(H\) count spanning directed paths after adding the new vertex. For \(k\ge2\) and \(4k\le L\), uniformly over odd residues \(h\bmod2^k\),
\[
 \left|2^{k-1}\Pr(H\equiv h\bmod2^k)-1\right|
 \le 2^{-\lfloor(L+2)/4\rfloor/2}+(k-2)2^{-L/30}.
\]
Thus every such residue occurs for all sufficiently long words; the count in each class is asymptotic to \(2^{L-k+1}\). This concerns coarse residues, not all exact path totals.

## The Fourier operator, not only the three-block average

Write \(Y=(H-1)/2\). At a Fourier character of effective order \(2^j\) on \(Y\), \(j\ge2\), interactions at distances greater than \(j+1\) disappear. Split the free word into \(R=\lfloor L/(j+1)\rfloor\) consecutive blocks of length \(j+1\), condition on their first and last bits, and also condition on the unused remainder. Let \(D=2^{j-1}\). Each block has \(j-1\) still free bits and identifies with its binary integer \(v\in\mathbb Z/D\); its reverse reading \(\operatorname{rev}(v)\) is a permutation of the same residues.

As in the three-block proof, each interaction of free interiors of adjacent blocks has phase
\[
     K(v,w)=\exp(2\pi \mathrm i\, t\,\operatorname{rev}(v)w/D)
\]
for an odd integer \(t\) (the sign depends on the convention). Nonadjacent interiors do not interact: the minimum separation already exceeds \(j+1\). Terms involving just one block give a unit modulus function \(u_i\) of that block. These include interactions with every fixed bit, both internal to the free stretch and at its prescribed ends.

View the adjacent-block interaction as the operator
\[
 (\mathcal K f)(v)=D^{-1}\sum_{w\bmod D}K(v,w)f(w)
\]
on normalized \(L^2(\mathbb Z/D)\). Orthogonality, oddness of \(t\) and the row permutation by reversal give \(\|\mathcal K f\|_2=D^{-1/2}\|f\|_2\) exactly. The full conditional character average is obtained by alternating this operator \(R-1\) times with multiplication by the \(u_i\)'s, and then pairing with the constant function. Multiplication costs nothing and both end vectors have norm one. Thus its absolute value is at most \(D^{-(R-1)/2}\), uniformly over the conditioned bits. In particular the same bound holds without conditioning. This extends the three-block Cauchy–Schwarz calculation to a chain without introducing a fresh buffer between Fourier gains.

## Sum the frequencies before interpreting the residues

There are \(D\) characters of effective order \(2^j\). Their total absolute contribution to the relative inversion error is at most
\[
       D^{-(R-3)/2}.
\]
For \(2\le j\le k-1\) and \(4k\le L\), we have \(R\ge4\), \(L<(R+1)(j+1)\), \((R-3)/(R+1)\ge1/5\), and \((j-1)/(j+1)\ge1/3\). Hence this contribution is at most \(2^{-L/30}\). The single order-two character is controlled by Gauss's two-bit windows with two fixed buffer bits: there are \(\lfloor(L+2)/4\rfloor\) windows, each with Fourier bound \(1/\sqrt2\). Summing gives the displayed relative error by Fourier inversion on \(Y\bmod2^{k-1}\), which is in bijection with the odd classes of \(H\).

More generally, at any effective order \(2^j\) the chain gives the bound \(2^{-(j-1)(\lfloor L/(j+1)\rfloor-1)/2}\) on the individual Fourier coefficient when there is at least one full block. The distinction between three and four full blocks is now explicit: three suffice after squaring for total variation; four suffice before squaring for relative, per-residue control.


## A partial endpoint block reaches one-third relative precision

[Gauss independently obtained the full-block quarter bound](https://github.com/eliottcassidy2000/math/commit/4c91d36a87616ccc601aa31f987af68ec55707a4). The last block need not be full. In fact let \(s=L-3k\ge4\); then the relative error is at most
\[
  2^{-\lfloor(L+2)/4\rfloor/2}+(k-2)2^{-L/30}
    +\frac{2^{-(s-2)/2}}{1-2^{-3/2}} .
\]
Thus **every odd residue occurs as soon as \(3k+4\le L\)** for all sufficiently large \(L\), and every relative count tends to one as soon as \(L-3k\to\infty\). This is uniform over prescribed ends.

Only orders with exactly three full blocks need a new argument. At order \(2^j\) put \(h=j+1\) and \(b=L-3h\in[0,h)\). We have \(b\ge s\ge4\). Use the \(b\) remaining bits as a fourth block and condition its two ends, just as with the full blocks. The final interior has \(B=2^{b-2}\) distinct forward register values, a subset of the \(D\) values required in a full fourth block. Its cross term from the preceding full block is exactly the restriction of the same Fourier matrix to these columns; there is no earlier cross term. For its normalized transfer from \(L^2\) on the \(B\) columns to \(L^2\) on the \(D\) rows, column orthogonality gives operator norm \(B^{-1/2}\). Explicitly the squared norm of the image of \(f\) is \(B^{-2}\sum_w |f(w)|^2\). The preceding two transfers cost \(D^{-1/2}\) each. After summing the \(D\) characters of this order, the net error is at most \(B^{-1/2}=2^{-(b-2)/2}\).

As \(j\) decreases by one, \(b=L-3(j+1)\) increases by three. The sum over the three-full-block orders is thus bounded by the geometric series displayed above, instead of paying a factor \(k\). With \(s=4\) this series is less than \(0.78\), and the first two errors vanish with \(L\), so the pointwise lower bound is strictly positive. This improves the uniform-in-ends coverage threshold without making a claim about the finest exact totals.
