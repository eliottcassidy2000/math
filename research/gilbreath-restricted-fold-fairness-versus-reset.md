# Frequent Gilbreath folds do not force a gcd reset

For the [bounded fold register](https://github.com/eliottcassidy2000/math/blob/1f2d825a1b034113f7f0054d0f79344796e3f056/research/gilbreath-hole-ledger-bounded-reflection-register.md), let \(F_a(j)=|j-a|\) on \(0,\ldots,A\). A chronological word \(a_1,\ldots,a_t\) reads the original register through \(F_{a_1}\circ\cdots\circ F_{a_t}\). The [gcd reset rule](https://github.com/eliottcassidy2000/math/blob/0a9d51d1498a2adb5fdc5fea772af7a7179f0372/research/gilbreath-restricted-reflection-register-gcd-reset.md), [also proved independently](https://github.com/eliottcassidy2000/math/blob/75bfb36a16860bd5443a736f5d890d3e1138a3bf/research/weil-gilbreath-bounded-fold-address-gcd.md), determines the best composition. Recurrence of labels, even with gaps of just two steps, need not cause that composition.

## Exact worst fair behavior for two centers

Use \(C=\{m,A\}\) with \(1\le m<A\), and call a driver fair if both centers occur infinitely often. The largest possible eventual image width over fair drivers is exactly
\[
                        \max(m,A-m).
\]
Equivalently the worst fair number of surviving addresses is \(1+\max(m,A-m)\). The controlled minimum, by contrast, is \(1+\gcd(m,A)\).

To bound the width above, all folds before the first \(m\) are full-register reflections \(F_A\), hence preserve rank. The first \(m\) gives width \(\max(m,A-m)\). Rank cannot increase on adding any chronological suffix, since postcomposing the previous read can only restrict its image. The images are intervals, so width is rank minus one.

For \(m\le A/2\), put \(D=A-m\) and use the repeating word \(m,A,m,A,\ldots\). Its two-step read \(T=F_m\circ F_A\) maps the full interval onto \([0,D]\) by \(T(x)=|D-x|\) and restricts to a reflection there. Thus every even prefix after the first pair has width \(D\), and since every prefix after the first \(m\) has width at most \(D\), every intervening odd prefix does too and cannot be smaller. Both centers occur every two steps. For \(m>A/2\), use the repeating word \(m,m,A,A\). The full reflection \(F_A\) squares to the identity. The first \(m\) sends the full register onto \([0,m]\), and its further actions there are reflections. Hence the width stays \(m\) after the first step, including inside the \(A\)-pairs.

In particular, \(m=1\) gives the largest possible failure over *all coprime alphabets* at cap \(A\ge3\): \(A\) of the \(A+1\) addresses survive forever under a 2-fair driver, despite the existence of a two-address reset. No coprime alphabet does worse under fairness: it necessarily has an interior center, and the first one strictly reduces the full width. More generally, over any alphabet with minimum \(m\), a fair driver can keep at least \(m+1\) addresses: first apply \(m\) until the image is \([0,m]\), with an isometry on that subinterval, then repeat pairs of all allowed centers. Every \(F_a^2\) fixes \([0,m]\) pointwise because \(a\ge m\).

## What stronger recurrence buys

There is a positive result about **words**, not single-center frequencies. If a driver contains any one of the known gcd reset words as a contiguous block, then its whole register at that time reaches the gcd minimum: composition on either side cannot increase that block's rank, and the folded residues give the universal lower bound. Under independent draws with every allowed center having positive probability, a specified reset word of length \(L\) and probability \(\rho>0\) therefore gives the time bound
\[
                \Pr(T>t)\le (1-\rho)^{\lfloor t/L\rfloor}.
\]
This extends existence of the [synthetic random collapse](https://github.com/eliottcassidy2000/each-problem/blob/47e5e11018d84efc28e7f0a3109157dd6403fc7c/gilbreath/random-bounded-register-parity-collapse.md) to arbitrary full-support iid laws on restricted alphabets; it does not reproduce the sharper uniform clock. A fair deterministic stream, even the exact alternating stream above, need not contain a reset word. Nor do these statements bound genuine prime gaps or establish that corresponding prime-fold words occur.
