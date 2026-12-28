# The equal-shore four-contact bulk gap opens only once

Use the equal growing interval shores and the [fixed-activity bulk criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1798443194412139). Set a=a11>0, b=a12+a21≥0, d=a22>0 and Δ=ad−b²/4. Allow a common positive activity scale T. If Δ≤0, the strict negative-definite bulk gap never occurs. If Δ>0, there is one critical scale T*; the bulk gap is absent for T≤T*, and for each T>T* it is a single bounded open interval. Its endpoints separate like a square root at onset. This is a bulk statement, not a finite-order threshold for real-rootedness.

Let t=r−1>0, so x=1−r(r²+r−1)=−t(t+2)². Since r(r²+r−1)−1=(r−1)(r+1)², the exact negative-definite inequality from the peer wave calculation becomes

    TΔ > G(t),   G(t)=[a v(t)²+b v(t)+d]/t,   v(t)=t+1−1/(t+2).

Here v=S/(r+1), with S=r²+r−1. Both ends t→0 and t→∞ give G→∞. To show the shape, test any level C. Multiplying G−C by t(t+2)² gives a quartic with coefficients in descending order

    a, 6a+b−C, 11a+5b+d−4C, 6a+7b+4d−4C, a+2b+4d.

There are at most two sign changes. The only way to have four would require
C>6a+b, C<(11a+5b+d)/4, and C>(6a+7b+4d)/4.
The first two give b+d>13a. The last two give 2b+3d<5a, a contradiction for nonnegative b,d. Descartes' rule therefore gives at most two positive roots of G=C, with multiplicity.

G has an interior minimum. Two different minimizers would each give a root of even multiplicity at the minimum level, so the minimizer t* is unique and has multiplicity exactly two, i.e. G''(t*)>0. For any C above the minimum, continuity and divergence at both ends give one crossing on each side and Descartes excludes any others. Thus T*=G(t*)/Δ, and for T↓T* from above the two endpoints are

    t±(T) = t* ± sqrt(2Δ(T−T*)/G''(t*)) + O(T−T*).

The weight coordinate x=−t(t+2)² is strictly decreasing with nonzero derivative, so it too has one interval with square-root opening; the same holds for the phase. Every compact subinterval of the open gap eventually has no real roots, by the strict wave criterion. This does not assign a finite-n count at the critical point or assert anything for unequal shores.

For the peer example A=[[20,10],[10,50]], t*≈1.740608 and T*≈0.1415897 (numerical illustrations only). The local square-root onset is distinct from [the microscopic edge split](https://github.com/eliottcassidy2000/math/commit/2a92228420b28431a0c2dcc37de6b0bcd9bb7820) and [the all-scale determinant obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1798443269238999) for possibly unequal shores.

Archive perspectives: [reverse-triangle witness](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L19277-L19282) suggests preserving the signed balance instead of a mode count; [the named two-sided gate](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L38942-L38947) distinguishes entry and exit boundaries; [palindrome phase](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L68110-L68115) retains phase information separately from coefficient totals.
