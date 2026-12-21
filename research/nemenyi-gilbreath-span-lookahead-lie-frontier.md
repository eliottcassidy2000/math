# The exact span/lookahead frontier for isolated Gilbreath apex gaps

The [span-h bank for h silent lies](https://github.com/eliottcassidy2000/math/blob/3f73fade8f11fd71df42783b90e2db74449d784a/research/littlewood-gilbreath-span-lie-exact-apex-bank.md) uses 4h+3 reads per selected gap and h extra endpoints. Allowing one more in the span saves two reads per gap and one extra endpoint. Increasing the span further can eliminate lookahead altogether.

Let s be the permitted maximum interval length, h≥1 the number of adversarial silent lies, and ℓ≥0 the number of extra endpoints after the last selected gap. Each endpoint parity and each interval parity can be queried at most once. There are m selected gaps with two unknown endpoints each. Assume their left endpoints lie at least s+1 from the known root of the tape and differ pairwise by more than 3s+1. For the necessary statements the final selected gap ends at the original right boundary. The exact fixed budget is:
```
Impossible,       if s<h or s+ℓ<2h;
(4h+3)m,         if s=h and ℓ≥h;
(4h+1)m,         if s≥h+1 and ℓ≥max(0,2h−s).
```
The impossibility holds even adaptively with distinct queries. The original prime-2 wall still uses zero of these reads; this concerns the separate normalized apex after binary certification.

## Exact cut bounds and the cheaper bank

Use the endpoint graph in Littlewood's proof: an interval read is an edge between its endpoints, and a direct endpoint parity is an edge to the known root. For each selected gap a--b, the singleton cut of either endpoint changes the target. Thus each corresponding vertex must have degree at least 2h+1 in any fixed bank. Their only common incident edge is a--b. This forces at least 4h+1 edges per pair; spacing prevents counting an edge for two different pairs. If s<h, even the full measurement menu has degree at most 2s+1<2h+1. At the rightmost target b it has degree at most s+min(s,ℓ)+1, so s+ℓ<2h also fails. In either case the two endpoint assignments differing only at that vertex have a common transcript after at most h lies each; this works against adaptive selection too.

When s≥h+1 and s+ℓ≥2h, the endpoints of each selected gap have at least 2h common neighbors. For the last pair there are s−1 ordinary common neighbors strictly to the left, min(s−1,ℓ) strictly to its right, and the known root via the two spokes. Their total is s+min(s−1,ℓ), which is at least 2h under the assumptions. Earlier pairs have at least as many available. Choose any 2h of these neighbors, query the two edges through each neighbor, and query a--b directly. This is exactly 4h+1 physical reads. The 2h+1 paths are edge-disjoint, so a majority of their parity reports recovers the gap despite h lies. Do this for each pair and XOR, with the known offset. This meets the singleton-cut lower bound. For the critical s=h case use Littlewood's two fringe cuts and the extra fringe spokes; that is the middle line.

For example a single isolated gap with two possible lies costs 11 reads at span 2 and lookahead 2, or **9 reads at span 3 and lookahead 1**, or **9 reads at span 4 and no lookahead**. The construction requires direct trusted measurement *requests* of those intervals, not forming interval sums from endpoint reports that may already be wrong. These are fixed synthetic parity-read statements, not a statement about realizing arbitrary actual prime gaps.
