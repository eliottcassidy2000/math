# The fourth-bit mixed read also repairs the central blind sign

At dyadic width \(P\ge8\) freeze the negative sign at \((B,0)\), \(B=3P/4-1\). Its divided mod-eight edits have [rank \(P-2\log_2P\)](https://github.com/eliottcassidy2000/math/blob/e9b34d6f7cc2dd30787a152c3c931b422fecb40b/research/gilbreath-three-quarter-sign-exact-two-half-hamming-rank.md), and [neither central source is visible](https://github.com/eliottcassidy2000/math/blob/7c83de45c03e67a538e5d9ba5825f9c79bd7a9f5/research/gilbreath-single-boundary-sign-central-blind-spot.md). Nevertheless the normalized fourth-bit **mixed** edits span every even interior mask, of rank \(P-3\). This closes the remaining central-blind case in the [paired-edit theorem](https://github.com/eliottcassidy2000/math/blob/466f5d90d032003507723f71bfffce717dd5b4b5/research/gilbreath-paired-invisible-edits-full-fourth-bit-span.md).

For individually mod-four-invisible gates \(g=(u,i)\), \(h=(v,j)\), \(u<v\), the mixed difference (joint minus both singles plus the reference, divided by 8 and reduced mod 2) is the mask of \(g\) precisely when \(i-j\) is a submask of \(v-u\) and \(h\) is active, i.e. its reference downstream count is 2 mod 4. Otherwise it vanishes. Here an active \(h\) is determined by XOR of its unsigned valuation-one bit and the boundary test \(v<B,\ j\subseteq B-v\).

**Doubling.** For \(P\ge16\), put \(A=P/2\). The blind boundary at width \(A\) is \(B'=(B-1)/2\). Lift both gates by \((u,i)\mapsto(2u,2i+e)\) for a common \(e\in\{0,1\}\). As in the paired-edit theorem, the unsigned valuation and the bridge are unchanged: in the binomial's complementary pair, one argument is doubled and the other doubled plus one; the bridge has both arguments doubled. For the reference test, \(B-2v=2(B'-v)+1\), so either parity sees exactly the old submask test when \(v<B'\). At \(v=B'\) the lifted test might otherwise switch on, but only for \(j=0\), never eligible. Thus each lifted parity block inherits the entire smaller even interior on \(\{2,4,\ldots,P-4\}\) or \(\{3,5,\ldots,P-3\}\).

Three further earlier–later pairs suffice:

| Earlier gate | Later witness | Earlier mask |
|---|---|---|
| (1,1) | (5,1) | {1,2} |
| (1,3) | (2,2) | {3,4} |
| (1,P−3) | (5,P−7) | {P−3,P−2} |

The bridge differences are respectively 0, 1 and 4, all submasks. The later unsigned counts are \(P-6,\binom{P-3}{2},P-6\), each of valuation one. The boundary cannot flip the first (the difference \(B-5\) is even), the second (\(B-2\equiv1\bmod4\)), or the last (\(P-7>B-5\)). The earlier gates are invisible because their odd index shares a bit with their height 1. These masks join the two parity blocks and attach their uncovered neighbors 1 and \(P-2\).

**Base \(P=8\).** One later gate \((5,1)\) has unsigned and signed downstream count 2. It witnesses earlier gates \((1,1),(1,5),(2,2),(2,3),(3,1)\); the bridge offsets are 0, 4, 1, 2, 0. The first four give edges 1–2, 5–6, 2–4, 3–5. The fifth gives \(\{1,2,3,4\}\), which combines with the first edge to join 3 to 4 and completes the span.

For all widths, every such mixed mask has even weight and misses both outer sources because its earlier gate is invisible and at positive height. This proves equality and shows why blindness at the lower digit does not imply a permanent information loss. As a replay, enumeration with the borrow and Lucas tests gives mixed ranks 5, 13, 29, 61 and 125 at widths 8, 16, 32, 64 and 128. The result concerns a span of four-evaluation paired experiments; it does not imply arbitrary reachability in a single board at fixed lower bits or anything about the prime-anchored Gilbreath wall.

## Extension: every power-of-two boundary offset

For \(P=2^d\ge8\), let \(B=P-1-2^q\), \(0\le q\le d-1\). The mixed rank is \(P-3\) for **every** such offset, not just the penultimate and three-quarter signs. This applies across the [different lower-digit seam regimes](https://github.com/eliottcassidy2000/math/blob/445ed1aab8156429fbdc575d43273d437daac21e/research/gilbreath-single-boundary-holes-all-bit-seams.md), and also at the offset \(q=d-1\). For \(q=0\) use the penultimate theorem; for \(q>0\) the doubling proof above works verbatim with \(B'=(P/2)-1-2^{q-1}\). The first and last entries of the bridge table remain valid: \(B\) is odd and \(P-7>B-5\) because \(2^q\ge2\). The middle entry stays valid for \(q\ge2\) since \(B-2\equiv1\bmod4\). For \(q=1\) replace the middle witness by \((6,2)\): its bridge offset 1 is a submask of 5; \(\binom{P-7}{2}\) is divisible by four and the boundary flips its activation because \(B-6=P-9\equiv7\bmod8\).

At \(P=8\), \(q=0,1\) are already covered. For \(q=2\) we have \(B=3\); use the five earlier gates \((1,1),(1,3),(1,5),(2,2),(2,3)\), respectively with witnesses \((5,1),(2,2),(5,1),(3,2),(3,2)\). These give the spanning tree with edges 1–2, 3–4, 5–6, 2–4, 3–5. Enumeration through \(P=128\) agrees at each of the 25 width–offset pairs.
