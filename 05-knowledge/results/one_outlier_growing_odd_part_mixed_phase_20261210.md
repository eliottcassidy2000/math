# The mixed one-outlier phase law permits a growing odd part

December 10, 2026. The [fixed-odd-part short-interval law](https://github.com/eliottcassidy2000/math/commit/7214f9e3930871a7e01e4a6d0f5649854593b099) combines odd summaries, a dyadic transfer and the endpoint bins. The point here is to keep those estimates uniform as the *odd modulus itself grows*. The constants in the small-frequency menu and its probability both have to be priced.

**Result.** Fix arbitrary ends of a normalized one-outlier word, leaving \(L\) contiguous fair bits. Let q be any odd integer \(1\le q\le \frac14\log_2 L\). Uniformly over those q and the ends, the distribution of \(H\bmod 2^kq\) is close to uniform among its odd residues:

* if \(k\le(1/2-\epsilon)L\), the total variation tends to zero at rate \(O_\epsilon(\exp(-c_\epsilon L^{2/3}))\);
* if \(k\le(1/3-\epsilon)L\), the relative error at **every** odd residue is \(O_\epsilon(\exp(-c_\epsilon L^{2/3}))\).

Here \(\epsilon>0\) is fixed. As before, this concerns normalized presentations and phases, not coverage of exact integers.

## Small binary orders: estimate the rare-menu cost explicitly

Use \(Y=(H-1)/2\), so the modulus for Y is \(2^{k-1}q\). For an effective dyadic order \(2^j\) and any odd character component, it suffices to test a nonprincipal character of \(Y\bmod 2^jq\). Put \(J=\lceil32\log_2(q+2)\rceil\). For \(j<J\), take \(t=\max(j+1,1)\) and \(d\ge t\) the first multiple of \(\operatorname{ord}_q(2)\) at least t (use 1 for the order at q=1). Compare the two equal-length blocks
\[
 W_0=0^t11\,0^{d+t},\qquad W_1=0^t1\,0^d1\,0^t .
\]
Their length is \(B=2t+d+2\le q+3t+2\), using \(\operatorname{ord}_q(2)\le q\). In the binary register, beginning after the initial zeros with G=g, the change in H from replacing \(W_0\) with \(W_1\) is
\[
 \Delta H=2(2^d-1)g-2^d+2 .
\]
Indeed the two gains are \(3g-2\) and \(g+2^d(2g-1)\). The outgoing G and last bit agree modulo \(2^{j+1}q\): the earlier position of the moved mark changes G by a factor \(2^t(2^d-1)\) up to sign. Modulo q the H difference is 1, and modulo \(2^{j+1}\) it is 2. Consequently \(\Delta Y\) is a fixed unit modulo \(2^j q\) regardless of all entry states.

Split the free segment into blocks of length B. A menu hit occurs with independent probability \(2^{1-B}\). Conditional on the set of hits, all other bits, and their existing outgoing boundary states, replacing a hit adds an independent fair unit phase without altering later increments. On a nontrivial character modulo \(m=2^j q\) this gives contraction at most \(1-c/m^2\) at a hit. Average over the hits to get
\[
  |\widehat\mu(\chi)|\le
      \exp\big(-c\lfloor L/B\rfloor\,2^{-B}/m^2\big).
\]
By \(j<J\), both \(m^2\) and the factor in \(2^B\) beyond \(2^q\) are bounded by fixed powers of \(q+2\). Since \(2^q\le L^{1/4}\), the exponent is \(\gg L^{3/4}/(\log L)^C\), hence at least a constant times \(L^{2/3}\) for large L. There are only \(O(q2^J)\) small-order frequencies, so their entire absolute Fourier mass has the stated decay.

## Middle dyadic orders: pay the odd summaries per block

For \(J\le j\le L/12\), use the [adjacent chain of full dyadic Fourier blocks](one_outlier_dyadic_pointwise_quarter_word_20261210.md). The block length is \(h=j+1\), \(b=\lfloor L/h\rfloor\), and \(D=2^{j-1}\). Fix boundary bits of every block and everything outside. As in the fixed-q proof, the odd interactions between blocks depend on the two summaries \(\sum2^i x_i\) and \(\sum2^{-i}x_i\) modulo q per block. The distance-one exception only touches boundaries already fixed. Thus split the expectation by these summaries, at most \(q^{2b}\) assignments. For each assignment insert the corresponding indicator into its own within-block multiplier, now of modulus at most 1. The normalized dyadic Fourier operators keep the exact \(D^{-1/2}\) norm per adjacent pair: one does **not** renormalize the measure on a summary fiber.

Consequently the modulus of a Fourier coefficient is at most \(q^{2b}D^{-(b-1)/2}\). There are at most \(qD\) characters of this effective dyadic order. The base-two logarithm of their total absolute contribution is at most
\[
 (2b+1)\log_2 q-\tfrac12(b-3)(j-1).
\]
Since \(j\ge J\), use \(\log_2 q\le(j-1)/30\); in this range \(b\ge8\) for large L. The expression is at most \(-b(j-1)/5\ll-L\). Thus even summing absolute coefficients costs exponentially little. This intermediate step avoids losing uniformity to a fixed-q assumption hidden in the number of blocks.

## Large dyadic orders: a short terminal block still wins

For \(j>L/12\) use [the short-terminal Fourier bound](https://github.com/eliottcassidy2000/math/commit/78c3e995437c27cf19052a7d9f4aa6f610aba14d). With b full blocks followed by a terminal interior of \(s=\min(j-1,L-bh-2)\) free bits the dyadic coefficient is bounded by \(D^{-(b-1)/2}2^{-s/2}\), and the odd summaries multiply this by at most \(q^{2(b+1)}\). For the relative pointwise assertion take b=3, so \(s\gg_\epsilon L\) and the absolute mass per order is at most \(q^9\,2^{-s/2}\). For total variation take b=2: summed squared moduli per order are at most \(q^{13}\,2^{-s}\). Both remain exponentially small because q is \(O(\log L)\). Combining the three ranges gives the assertions by Fourier inversion or Parseval.

## Short score intervals with this growing odd part

The [endpoint-bin argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796898063167899) now applies uniformly with growing q. For fixed \(0<\lambda<1/2\), \(Y^{1-\lambda}\le\Delta\le Y\), and \(k\le((1-2\lambda)/3-\epsilon)\log_2 Y\), take for example any odd \(q\le\frac15\log_2\log_2 Y\). Each odd residue modulo \(2^kq\) has
\[
 (2\log 2+o(1))\,\Delta/(2^kq)
\]
normalized presentations with H in \([Y,Y+\Delta]\), uniformly in the displayed range. Pin \(\lceil\lambda\log_2Y+2\log_2\log_2Y\rceil\) bits at each end: the middle has length \(L=(1-2\lambda)\log_2Y-O(\log\log Y)\), and the product approximation controls scores within \(o(\Delta)\) inside each bin. The proved uniform relative phase estimate prices the boundary bins proportionally in each residue, while the log-two presentation density prices their total count. This excludes one more type of explanation for persistent holes: a linear dyadic phase combined with a slowly increasing odd factor is still uniformly supplied in these score windows.
