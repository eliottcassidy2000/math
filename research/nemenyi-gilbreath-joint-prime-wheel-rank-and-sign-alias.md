# Joint wheel, rank, gap histogram and strict signs do not determine the integer apex

For each wheel modulus \(M\), each required rank difference \(K\ge6\), and arbitrarily large even scales \(L\), there are two locally admissible six-site patterns with all the following identical:

* the raw half-gap histogram and total span;
* the next half-gap (the final gap of the displayed word);
* every named prime residue modulo \(M\);
* the sign at **every** comparison in the full integer triangle, including the last one.

Their half-gap apices are \(1\) and \(L+1\). Under Dickson's prime-tuples conjecture, they occur arbitrarily far out as genuine consecutive-prime windows within a *single* consecutive-prime block, with start ranks separated by exactly \(K\). Choosing \(K\) divisible by any prescribed \(R\) matches rank mod \(R\) as well. This does not prescribe the common rank phase and does not address the wall at prime 2.

## The two folds

Use the half-gap words
\[
 (2L,3L,7L,L\mid4L-1),\qquad
 (L,3L,7L,2L\mid4L-1).
\]
The same two entries were swapped, so the next half-gap stays fixed and the multiset agrees. This pair does not fix the last *pre-append* half-gap. The comparison signs and the apex use all five written gaps.

The intermediate rows are
\[
\begin{array}{c|c}
 (L,4L,6L,3L-1)&(2L,4L,5L,2L-1)\\
 (3L,2L,3L+1)&(2L,L,3L+1)\\
 (L,L+1)&(L,2L+1)\\
 (1)&(L+1).
\end{array}
\]
The signs (right value minus left) are identical row by row: \(++-+\), \(++-\), \(-+\), \(+\). Every comparison is strict for \(L\ge2\). All parities also agree.

## Admissibility and joint rank control

Use ordinary site offsets within each six-site pattern by doubling cumulative half-gaps. Each nonfinal site is a multiple of \(2L\) and each final site is \(34L-2\). Choose \(L\) divisible by \(M\), by 2, and by every prime at most \(K+6\). Start the second pattern at ordinary offset \(S=2L(K+20)\). Between the two patterns insert \(K-6\) marked sites at offsets \(2L(18+j)\) for \(j=0,\ldots,K-7\) (none if \(K=6\)). These lie strictly between the two patterns. The resulting \(K+6\) named sites occupy at most the residues \(0,-2\) at every small prime, and only residue 0 at 2. A larger prime exceeds the number of sites, so it also cannot be covered. The entire joint tuple is therefore admissible. For corresponding slots, the residues modulo \(M\) agree because \(S\) and \(2L\) are divisible by \(M\) and the two final perturbations are the same.

For any allowed common starting residue modulo \(M\), use the same CRT blocker argument as in the [separate-anchor construction](hadamard-gilbreath-one-transfer-beats-every-fixed-wheel.md), but impose it for the entire finite joint tuple. For every unmarked integer offset between 0 and the last named site, take a distinct prime larger than the span and not dividing \(M\), and force that offset to be zero modulo its chosen prime. This kills no named site. The CRT leaves a progression, and the named prime forms within it are admissible: primes dividing its modulus kill no named form, while the other primes see the original admissible tuple up to a bijection. Dickson then makes all named sites prime infinitely often; all unmarked interlopers are composite at sufficiently large anchors. The block has exactly six sites in its first window, then \(K-6\) intervening sites, then six in the second window. Thus the starts differ by exactly \(K\) in rank.

The wheel and sign statements are unconditional, but the rank statement here is a consequence of the conditional joint consecutive realization, not a new unconditional prime example. This adds a shared rank mark to the [strict-sign wheel obstruction at separate anchors](https://github.com/eliottcassidy2000/abstract-structures/blob/3e9e87ad53e9e72aeaf265b67c7032737539deb6/abstract-concepts/gilbreath-real-prime-positive-driver-transfer.md), while imposing the stricter requirement that the raw gap histograms agree.


## Stronger variant: also keep the last raw gap before the append

For any \(K\ge7\), use seven-site windows with half-gap words
\[
 (2L,3L,8L,L,3L\mid8L+1),\qquad
 (L,3L,8L,2L,3L\mid8L+1).
\]
Now the **last pre-append half-gap is \(3L\) in both**, and the appended half-gap, the complete histogram and the span also agree. The two intermediate triangles are
\[
\begin{array}{c|c}
 (L,5L,7L,2L,5L+1)&(2L,5L,6L,L,5L+1)\\
 (4L,2L,5L,3L+1)&(3L,L,5L,4L+1)\\
 (2L,3L,2L-1)&(2L,4L,L-1)\\
 (L,L+1)&(2L,3L+1)\\
 (1)&(L+1).
\end{array}
\]
For \(L\ge2\), all the sign sequences are strict and equal: \(++-++\), \(++-+\), \(-+-\), \(+-\), \(+\). In ordinary gaps each window has nonfinal offsets multiple of \(2L\), and final offset \(50L+2\). Take \(L\) divisible by \(M\), by 2, and by all primes at most \(K+7\). The second anchor is \(2L(K+30)\); insert \(K-7\) offsets \(2L(26+j)\) between the windows, starting at \(j=0\). The same argument applies with small-prime residues \(0,2\) instead of \(0,-2\) and \(K+7\) named sites. Thus this variant retains the penultimate raw-gap mark as well as the histogram, every comparison sign, and conditional rank alignment.

The rank-padding mechanism also appears independently in the [joint-rank zero-versus-four construction](euler-gilbreath-transfer-paired-rank-wheel.md). The point of these words is that the *comparison signs* and the *histogram* survive jointly with it, and the cool apex is exactly 1 rather than zero.
