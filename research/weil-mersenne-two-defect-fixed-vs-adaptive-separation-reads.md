# Two endpoint defects: exact fixed and adaptive separation-read budgets

Take one **named** layer of an odd Mersenne clock, N=2^m−1, m≥3 odd. The [two-defect theorem](https://github.com/eliottcassidy2000/math/blob/1fba584bb59c846a02f0e850dcad6b4146da3860/research/weil-mersenne-clock-mod-two-endpoint-defect-and-fractional-cost.md) says the half-integrality mask in the layer is a cyclic interval of positive even length in its step coordinate. Its length determines endpoint separation up to sign, since the complementary arc has odd length. Queries read individual mask bits, with no errors and no supplied endpoints. The task is the separation, not the translation.

**Exact budgets.** Fixed queries need N−1 coordinates. Adaptive queries need (N−1)/3+2. The promise is physically full: every allowed interval occurs on the one-hole-per-layer slice. Given any two defect positions, use their midpoint as a common start for two directed hole paths. Their respective lengths are L and N−L, where L is the nonzero displacement from the midpoint to the first defect. Partition the m labeled powers by the binary expansion of L, then order each part arbitrarily. The midpoint has even degree and the two endpoints have odd degree. Now use uniqueness of the even primitive in the named layer.

## Fixed reads

With one unread site, the even weight determines its bit, so N−1 suffice. With any two unread sites there are two feasible intervals of different length which differ only there. If the sites are nonadjacent, choose the unique even-length interior arc between them, then add both endpoints. Its interior is nonempty. If adjacent, take two consecutive sites immediately beyond the unread pair and compare that interval with the four-site interval extending over the pair. Both arguments work also for N=7.

## Adaptive lower bound

Write N=3k+1. After any k queries answered 1, at least one interval of three consecutive sites is unqueried: each query hits only three of the N triples. Both a complement with exactly those three zeros and a complement with one zero anywhere inside the triple are feasible. One more query cannot resolve the length: if it queries inside that triple choose the singleton there; otherwise choose it anywhere in the triple. The two answers agree. Thus at least k+2 reads are needed.

## Adaptive construction and small-tail certificates

Scan 0,3,6,…,3k up to the first bit different from the initial bit b. If none differs, the opposite run is contained in a gap of at most two unread sites, so its size is uniquely fixed by parity. Otherwise, write the first difference position as t=3j and let e be the number of preceding opposite sites and f the number of opposite sites beginning at t. Then 0≤e≤2, 1≤f≤N−t and e+f≡b mod 2. The opposite run cannot wrap past 0, which was read. Put r=k−j, so the scan has used j+1 reads and f≤3r+1.

If r≥4, binary search locates f with at most ceil(log2(3r+1))≤r reads. Parity leaves at most two possibilities for e, separated by one probe. If r=0, f=1 and at most one further read suffices. The remaining three tail sizes L=4,7,10 require respectively 2,3,4 additional reads, using the decision certificates below. A node [axis,threshold,below,atLeast] queries e≥threshold (axis 0, site t−threshold) or f≥threshold (axis 1, site t+threshold−1). A leaf returns e+f. Convert it to the even run length by complementing if b=1.

```json
{"4,0":[0,2,[1,3,2,4],[1,3,4,6]],
"4,1":[0,1,[1,2,1,3],[1,3,3,5]],
"7,0":[0,1,[1,3,2,[1,5,4,6]],[1,4,[1,2,2,4],[1,6,6,8]]],
"7,1":[0,1,[1,4,[1,2,1,3],[1,6,5,7]],[1,5,[1,3,3,5],[1,7,7,9]]],
"10,0":[0,1,[1,3,2,[1,7,[1,5,4,6],[1,9,8,10]]],[1,4,[0,2,[1,2,2,4],4],[1,8,[1,6,6,8],[1,10,10,12]]]],
"10,1":[0,1,[1,2,1,[1,6,[1,4,3,5],[1,8,7,9]]],[1,3,3,[1,7,[1,5,5,7],[1,9,9,11]]]]}
```

This meets k+2 in all branches. Exact replay ran the policy on every starting site and every positive even length through the 511-clock: maxima on N=7,31,127,511 were 4,12,44,172, respectively. Each certificate can also be checked on all pairs 0≤e≤2, 1≤f≤L with the indicated parity. The all-length proof does not depend on the replay.

## Distinctions across the archive

The [marked-layer budget](https://github.com/eliottcassidy2000/abstract-structures/blob/c41a506d817a0fbcc9e97c8cb6cb9b0bcde33f45/abstract-concepts/mersenne-rainbow-single-layer-fibers-and-sharp-marked-layer-cover.md) reads entire layers to recover a **valid packing**; here we read coordinates inside one defective layer to recover **only** a separation. The [exact-versus-noisy read card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) explains why a known length is not a short fixed bit bank. The [marked Young-boundary read](https://github.com/eliottcassidy2000/math/blob/22a21c7f9360c88f1e27055e7f9659ab7c5f7b9e/research/riemann-doubled-two-polarity-apex-recovers-young-boundary.md) suggests using the first observed crossing rather than a terminal comparison; here that crossing plus parity reduces two hidden boundaries to a short tail. No construction of actual prime-gap runs follows from this finite control.
