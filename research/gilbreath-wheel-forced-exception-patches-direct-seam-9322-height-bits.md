# Wheel-forced exception patches and an aligned direct-seam certificate with 9,322 height bits

Combine [Hadamard's valid uniform cap67 patch](https://github.com/eliottcassidy2000/math/blob/ab2bd58160fba9031bf9294426367a2f6cbf7ead/research/hadamard-gilbreath-exception-cap70-parity-interval-37-gap-certificate.md), [Euler's direct composite blocker](https://github.com/eliottcassidy2000/math/blob/bd579d4045a92bd135725b7bd5b03cc8292e9619/research/euler-wheel-prime-cap-local-composite-blockers.md), the [wheel envelope](https://github.com/eliottcassidy2000/math/blob/c31c8444a2bdca4417e70125b48ceefcdaf71cfd/research/gilbreath-cap-cover-extremal-wheel-paths-indexed-prime-endings.md), and [Hadamard/Lagrange's direct-seam stitching](https://github.com/eliottcassidy2000/math/blob/f6b1f79e8297bfb4a7f8b2c005542597fb1d9df7/research/hadamard-gilbreath-direct-seam-variable-cap-pareto-2060.md). This is a finite, aligned certificate on the million half-gaps. Neither a deep-shell shortcut with a single mark nor a supplied binary row is used.

## 1. The wheel envelope can actually force all the required patch values

For every interval between verified indexed anchors, let E_i and L_i be its earliest/latest parity-compatible wheel sequences. For any interior half-gap a_i the following are safe enclosing bounds:
  U_i=(L_(i+1)−E_i)/2,
  lower_i=max(positive parity minimum, (E_(i+1)−L_i)/2), rounded up to its supplied half-gap parity.
The upper endpoint is exact in the wheel completion model; the lower endpoint here is a sufficient bound (not claimed exact). If E_i=L_i and E_(i+1)=L_(i+1), the raw half-gap is forced without a new magnitude read. The same observation may be obtained if the interval bounds themselves happen to coincide.

Use the valid Hadamard cap67 proof at depth10: outside raw cap69, the 15 named high raw half-gaps, the parity-interval patch masks, and the two-step unit-wheel reduction outside their cones. Every ordinary interval needs a cap69 certificate. Its nearest candidate phases are now retained rather than discarded after the cap test. Each exceptional gap already has its actual endpoints and ranks supplied, so it is exact and at most77; together with the ordinary cap69 this also certifies the needed global cap77. There is no independent second cap-77 witness chain. The candidate wheel includes3,5,7,... through P; the initial exact base ends beyond these small factors.

The original 67 exact patch positions are:
```
center    exact mask (bit 0 represents center−10)
149687    32640
325850    2096640
415067    32256
491235    7936
515908    1024
566212    8064
597309    1024
681368    3072
685901    3840
733586    65024
786920    3584
887311    7936
925060    3072
941551    1024
983013    3840
```
Using the anchor-specific envelope bounds, we replay the actual interval propagation and remove exact measurements already fixed or no longer needed. The cap-cover counts below use the entire nested plan of §2: smaller raw caps in the early prefixes, raw69 outside the exceptional gaps later, with all corresponding boundary anchors supplied. There are 23 ordinary intervals and 15 exceptional pairs.

| sieve cutoff P | ordinary witness jumps incl. right endpoints | additional prime anchors beyond all named endpoints | of the old 67 gap observations already forced | further exact gap reads sufficient |
|---:|---:|---:|---:|---:|
|97|26551|26528|19|44|
|509|3369|3346|36|25|
|2039|107|84|67|0|
|3761|24|1|67|0|

At P2039, all 67 old patch values are already forced by the same anchor bank which establishes the cap. This eliminates the separate exact patch-read bill entirely, conditional on the indexed ending word and those anchors. At P3761 only one ordinary jump violates the cap in the no-extra-anchor bank. Its ambiguity block is indices 1012098..1012101; cut1012099 has earliest left15684983 and latest right15685123 (allowed raw gap140, actual raw gap96 ending at15685079). The only extra composite in the block is
  15,685,123 = 3851 * 4073.
Delete just this number by its multiplication receipt. Exact replay of all 23 original intervals at cutoff3761 now gives no cap failure, **no additional prime anchor, no extra patch-gap reads**, and still 1,811 ambiguous prime labels. All 67 needed patch values remain uniquely determined in this same envelope. This does not remove the named nested endpoint or exceptional-pair prime anchors themselves, their indexed ranks, or the supplied parity tape. The P3761 sieve is also substantive computation.

For reproduction, at each ordinary anchor interval keep the backward/latest chain after farthest-greedy succeeds. Use the formula above to initialize parity intervals at patch leaves, setting exceptional gaps exactly from their two supplied endpoints. In each depth-two or depth-ten difference propagate
  u'=max(u_0-l_1,u_1-l_0),
  l'=max(0,l_0-u_1,l_1-u_0), rounded up to child parity.
This encloses all correlated completions. Test the original patch masks, then remove forced and other redundant reads one at a time and replay. At 2039 and 3761 every original queried gap is forced before any such extra read, and the full cap67 at depth10 follows from the old valid patch+wheel proof.

## 2. Direct-seam shell recursion starting from the derived row10 cap67

Every prefix with actual raw cap>67 uses the above uniform cap67 at row10, restricted to the prefix, rather than paying height steps from cap77. Smaller prefixes use their separately certified raw caps (within the same nested cap cover). For each prefix n let B be that starting cap, choose odd lookdown K=floor(n/B), derive exact binary row R by the alternating shell method, and recurse directly on prefix R. The known leading1 at row R extends forever on the finite tape because every later half-gap row is binary and |1−2b|=1. No per-endpoint parity suffix is needed.

At every odd cap only the windows with odd *target* parity can hit that odd cap, so omit the other danger windows. At row0 when the raw cap is odd, positivity gives the initial drop free: a positive seed window is either all C (its positive-depth apex zero) or has a strict seed and cannot reach C. We use this automatic first drop only on the raw positive row, not at row10. All other odd-cap steps use the one additional named distinguishing bit per strict mark as in the prior sparse shell proof. When multiple prefixes use the same source row and cap, greedily stab their intervals jointly as in Hadamard's shared-mark proof.

The specific f=1 schedule (before the three free raw positive steps and shared-count improvement) is:

| prefix n | raw cap | starting row/cap | K | derived binary row | ordinary marks |
|---:|---:|---|---:|---:|---:|
|1048576|77|10 / 67|15650|517077|1650|
|517077|77|10 / 67|7717|255238|1650|
|255238|74|10 / 67|3809|126269|1650|
|126269|66|0 / 66|1913|61736|1584|
|61736|57|0 / 57|1083|30740|1190|
|30740|43|0 / 43|714|15278|672|
|15278|43|0 / 43|355|7726|672|
|7726|36|0 / 36|214|3855|458|

The direct base of **3,855 half-gaps**, through prime36,343, is verified by exact ordinary folding. The initial 9,526 marks reduce to9,386 after deleting three free raw odd stages and then to **9,322 height bits**, since the three shared source-row10 cap67 banks jointly need134 marks instead of198. All resets remain the same. There is no unproved single-mark deep jump. These counts do not use the additional wheel free raw even-cap drop, so are not asserted optimal.

For comparison, schedules with the derived row10 start and divisors f=0.7,0.8,0.95,1.25 yielded respectively (ordinary marks, direct base) (11333,2168), (10173,2948), (9864,2722), (9758,4056). Those alternate counts are before sharing and free raw positive reduction.

## 3. What is supplied and what is proved

For the f=1 schedule at cutoff3761:
- the named indexed nested endpoints and 15 named exceptional pairs (38 new prime anchors outside the direct base, with identities/ranks), and raw top parity tape are supplied;
- wheel exclusions through3761 plus the single multiplication proof above force every needed finite cap and patch gap, with no extra internal anchor or exact patch-gap observation;
- observe the 9,322 selected higher row bits. They certify the recursive shell resets, with direct verification of the 3,855-gap initial head; no externally supplied binary row is needed.
- If all 9,322 bits must be recovered despite one wrong XOR answer, a shortened Hamming bank with 14 check dimensions suffices at 9,336 queries and 27,966 physical bit incidences; this is the exact full-vector fault optimum, not protection for the other supplied inputs.

This is a complete finite *conditional-on-the-indexed-ending-word-and-marked-bits* certificate; it substantially separates arithmetic cap and magnitude information from needless full reconstruction. It does not yet provide the raw higher row bits from parity alone or prove the source hypotheses recur with unbounded n. The wheel cutoff is near the square-root range of this finite prefix and must not be passed off as an inexpensive uniform infinite sieve. At cutoff2039 the 84 additional anchors give a genuine lower-sieve tradeoff with the same inferred patch values and height counts.
