# A frequency-free complexity floor in the actual Collatz return clock

December 11, 2026. The [return-clock obstruction](https://github.com/eliottcassidy2000/math/commit/c7ef026b5eeede16f6a251268e22fe0993a890cb) gives a factor-complexity slope of \(3.1196318\ldots\) when a hypothetical positive integer survivor at the 16-visible-digit fork has a limiting long-return frequency, and \(1.5598\ldots\) without it. Here are two frequency-free improvements for the **un-padded** short/long word \(w\):

* Every such word has \(p_w(n)\ge 2n-O(1)\) for all \(n\).
* If \(w\) is recurrent (every finite factor appears infinitely often), then \(\limsup p_w(n)/n\ge3\). In particular a recurrent survivor having eventual complexity \(p_w(n)\le(3-\epsilon)n\) is impossible.

These conclusions do not establish existence of an integer survivor or a frequency for all two-return words. They distinguish recurrence of factors from eventual periodicity and from the separate [two-place transcendence restriction](https://github.com/eliottcassidy2000/math/commit/c70bc3274918397193027c816c04771b319206bf).

## The arithmetic input

Write \(B=3^{43}\), \(\rho=2^{90}/B\), and let \(S_j\) count weighted slots (short \(=1\), long \(=2\)) before genuine return \(j\). The fork formula gives \(x_j=O_x(\rho^{S_j})\). In an infinite positive integer run the readings are pairwise distinct: an equality would close the intervening strips, whose mean gap would be \(90/43>2\), whereas multiplying their affine equations along a positive integer loop gives mean gap at most 2.

Equal \(n\)-factors at \(i<j\) correspond to return compositions with the same weight \(m=S_{j+n}-S_j\). Taking the difference of the affine equations and using coprimality gives \(B^m\mid x_j-x_i\). Therefore
\[
                     m\log B\le S_j\log\rho+O_x(1).             \tag{1}
\]
If the long-return frequency exists, then \(S_j=\alpha j+o(j)\) with \(1\le\alpha\le2\). Uniformly for \(j=O(n)\), \(m=\alpha n+o(n)\) and \(S_j=\alpha j+o(n)\). By (1), all factors starting before \((\log B/\log\rho-o(1))n\) are distinct. In particular the slope in this case is strictly more than three. The issue is to deduce a frequency from an allegedly low-complexity orbit rather than assume it.

## A one-sided special-word argument at slope two

This is the one-sided form of the [Dykstra–Ormes–Pavlov generic-measure argument](https://cs.du.edu/~rpavlov/DOPpaper.pdf), specialized to one right-special word and proved here to avoid imposing recurrence on the seed word. A length-\(n\) factor is right-special if it can be followed by either letter. For a one-sided binary word every factor has a right extension, so
\[
        p_w(n+1)-p_w(n)=\#\{\text{right-special length-}n\text{ factors}\}.
\]
For a non-eventually-periodic word this difference is always at least one: if each length-\(n\) state had one successor the finite successor graph would give eventual periodicity. An integer survivor cannot be eventually periodic by the affine cycle test.

Suppose \(p_w(n)-2n\) is unbounded below. At infinitely many new record lows (shifted back one index) we therefore have \(p_w(n)<2n\) and exactly **one** right-special factor \(v_n\). Every factor of length \(p_w(n)+n\) contains \(v_n\). Otherwise it contains more than \(p_w(n)\) overlapping \(n\)-blocks, so one repeats. All the \(n\)-blocks between the repeated copies have a unique successor, which forces a periodic tail in the actual word, a contradiction. This uses arbitrarily long blocks of the actual one-sided word, not artificial left extensions.

Consider the compact one-sided shift orbit closure of \(w\). All of its words occur in \(w\). For any ergodic invariant measure, choose a generic point \(y\). The factor \(v_n\) occurs in the first \(p_w(n)+n<3n\) symbols of \(y\). Its frequency of the long letter must approach that measure's long-letter probability, since the starting index is \(O(n)\) and the error in every prefix frequency of \(y\) is \(o(n)\) uniformly up to that bound. More explicitly, for such a prefix the long count is \(L\mu([1])+o(L)\), and subtraction at the two endpoints yields \(n\mu([1])+o(n)\), even if the starting index stays bounded. So **all** ergodic measures have the same long-letter probability. By ergodic decomposition every invariant measure then has this probability, and all subsequential empirical measures of \(w\) are invariant. Hence the long-return frequency of \(w\) exists. This contradicts its low complexity via (1), proving \(p_w(n)\ge2n-O(1)\). One can run the same argument with every fixed test factor instead of the long letter, thereby recovering uniqueness of the invariant measure as well.

## Recurrence raises the upper slope to three

If every factor of \(w\) repeats infinitely, extend it to a two-sided point \(x\) of exactly the same language, using occurrences of successively longer prefixes of \(w\) at positions tending to infinity and taking a compactness limit of their translated surroundings. The right half is \(w\). Every factor of \(x\) occurs in \(w\), and hence repeats arbitrarily far to the right of \(x\); thus \(x\) is recurrent and aperiodic. Its two-sided orbit closure is transitive and has the same factor complexity.

[Dykstra, Ormes and Pavlov, Theorem 1.4](https://cs.du.edu/~rpavlov/DOPpaper.pdf#page=3) gives unique ergodicity of this subshift if \(\limsup p_w(n)/n<3\). This needs recurrence, not minimality or uniform recurrence. Unique ergodicity supplies the long-return frequency in its right tail. The arithmetic bound (1) then forces the larger slope \(3.1196318\ldots\), a contradiction. The same conclusion holds if a finite prefix can be removed to leave a recurrent word; the arithmetic test can simply start at that later genuine return.

So sub-three upper complexity is possible for a hypothetical survivor only in the nonrecurrent, frequency-free case, and even there its lower complexity is now at least two. This is an obstruction to low-complexity switching in the arithmetic fork, not a proof of Collatz convergence.
