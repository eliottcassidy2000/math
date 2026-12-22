# A single physical rank guard replaces two deletions: 509 and 499 weak-seed charts

Follow [the sharp ordinary 599 cutoff and single deletion at 593](https://github.com/eliottcassidy2000/math/blob/b83eb31627d8795863dba9b234056ac570a5c2a0/research/hadamard-gilbreath-sharp-599-streaming-single-guard.md), and Gauss's independent extension through cutoff547. Keep precisely the same 2^20-gap anchored tape and 74,999-gap prefix, depth120. These are universal finite certificates on the indexed wheel, not a proof of Gilbreath.

The named guard removing 779299 passes down to **509**, fail at the immediately preceding prime cutoff503. The 503 failure is again at rank 62375, apex2, and has another composite at the *same physical input rank*: 779279=509*1531 at rank62415, where the earlier failed tape had 779299=599*1301. The two values differ by 20, but the important identification is the same rank, not the numeral. Removing both composites passes at 503 and 499. More directly, the single exact physical mark x_(62415)=779327 also passes at 499, even if both composites are allowed at other ranks. The mark fixes the actual prime at that address, not the entire row.

Exact streaming replay using the previously proved boundary state and same anchors:
| Wheel | removed addresses or fixed mark | flexible sites | legal transitions | peak states | merges | outcome |
|---:|---|---:|---:|---:|---:|---|
|587|779299|5945|556975|3150|64707|pass|
|577|779299|6189|589282|3150|69238|pass|
|563|779299|6969|974680|16333|135122|pass|
|547|779299|7499|1153476|16333|165736|pass|
|541|779299|7808|1217504|16333|176387|pass|
|523|779299|8105|1298806|16333|190371|pass|
|509|779299|8718|1525367|16333|230876|pass|
|503|779299|8998|725586|3408|97718|fail (2)|
|499|779299|9313|798215|3408|110718|fail (2)|
|503|779299,779279|8994|1870789|19184|289794|pass|
|499|779299,779279|9309|2081589|19184|332743|pass|
|499|x_(62415)=779327|9310|2084674|19184|333128|pass|

The one-deletion cutoff 509 is sharp **for that specified deletion**, by nested wheel monotonicity and the explicit 503 failure; it is not claimed optimal over all possible single deletions. The two-deletion and rank-pin charts are not claimed sharp below 499. Passing charts use the same subsequent cutoff139 extension to certify the leading wall through rank292391.

A literal second failed window (positions 62375..62496) is:
778733, 778747, 778759, 778769, 778777, 778781, 778819, 778831, 778847, 778871, 778873, 778879, 778903, 778907, 778913, 778927, 778933, 778951, 778963, 778979, 778993, 779003, 779011, 779021, 779039, 779063, 779069, 779081, 779101, 779111, 779131, 779137, 779159, 779173, 779189, 779221, 779227, 779231, 779249, 779267, 779279, 779321, 779341, 779347, 779351, 779353, 779357, 779377, 779381, 779489, 779497, 779507, 779521, 779531, 779543, 779561, 779563, 779573, 779579, 779591, 779593, 779599, 779609, 779617, 779621, 779657, 779659, 779663, 779689, 779699, 779707, 779731, 779747, 779749, 779761, 779767, 779771, 779791, 779797, 779827, 779837, 779869, 779873, 779879, 779887, 779899, 779927, 779939, 779959, 779981, 779983, 779993, 780029, 780037, 780041, 780047, 780049, 780061, 780119, 780127, 780139, 780173, 780179, 780191, 780193, 780211, 780223, 780233, 780253, 780257, 780287, 780323, 780343, 780347, 780371, 780379, 780383, 780389, 780397, 780401, 780421, 780433

For replay, use the previous standalone forward verifier, changing the list of removed labels in its check call. To pin a named rank instead of removing candidates, compute that rank's index j* in the candidate bank; in both greedy earliest and latest scans, force j* at the specified rank, and then continue their recursions starting from j*. The earlier/later prefix and suffix extension theorem still holds within each anchored interval, hence the same transducer certifies every compatible tape. All listed runs fully completed; the next lower scans were not pursued to completion yet.

Archive bridges: [one marked affine orbit surviving unmarked planes](https://github.com/eliottcassidy2000/math/commit/b6cacf74ed932cbcb29bd3c6657c03ac89a666fc) isolates a single position after the bulk constraints; [marked-composite exclusion](https://github.com/eliottcassidy2000/math/commit/daaae541b6e831d9aa3c6590c923216e16749159) keeps the actual forbidden integer, not just a loose congruence; [Collatz named ray and six local vetoes](https://github.com/eliottcassidy2000/math/commit/c1926580956de0d90e3042ab6f0761fe08f99086) separates shared source positions from independent candidate points. Here two different composite values expose one exact index, so a physical marked read can replace separate sieves.
