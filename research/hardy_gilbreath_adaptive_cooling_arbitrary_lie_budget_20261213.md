# Repeated discrepancy sets give the exact adaptive price for every lie budget

[The adaptive lower bound](https://github.com/eliottcassidy2000/math/commit/3e53aea147a1a813a5379088583740999257655a) applies to every integer lie budget e. The upper bound also holds for every e: in a verified binary window with a q-group odd-parity certificate, the exact worst-case number of adaptive linear reads is **m(q,e+1)+e**, where m(q,d) is the shortest length of a dimension-q binary linear code of minimum distance d. This closes the gap left by the earlier one-round audit for e≥7, without assuming a code that corrects e errors all at once.

**Iterated audit.** Read the m coordinates of a distance-(e+1) code on the q marked group bits, normalizing by the known target's codeword. Let S be the set of discrepancies, and let B=e be the unread audit budget. Run the following:
```
while true:
    if |S| > B: reject
    if S is empty: accept
    reread each of the coordinates in S exactly once
    B ← B − |S|
    S ← the subset whose reread still disagreed
```
Each round spends |S|≥1 reads and only begins when those reads fit. The sets are nested. Acceptance certifies the odd group witness, not a general high-weight classification.

**Invariant.** If the target is the true tape, it has at most B−|S| lies remaining. Initially |S| were spent on the code reads. A round with w=|S| and s subsequent discrepancies subtracts s from that allowance, changing B−w to (B−w)−s, exactly the new value of B−|S|. Thus the genuine target is never rejected.

For any competing true group codeword, let r be the number of true differing bits in S. Its remaining lies are at most 2r−|S|−1. This is initially true by the distance of the code: distance from the received code word is at least e+1+|S|−2r. In a round, let c be the number of true differing bits that remain in the next discrepancy set. The rereads use r+s−2c lies for this competitor. Its remaining allowance is at most
```
(2r−|S|−1)−(r+s−2c)
  = 2c−s−1 − (|S|−r)
 ≤ 2c−s−1 .
```
That is the same invariant on the smaller set; if that set is empty the bound is −1, impossible. Hence the algorithm never accepts a competing word. Termination follows from strict reduction of the read budget on every nonempty round.

The lower bound again restricts any adaptive strategy to deleting subsets of the q true hits. Through m−1 queries on the truthful path some nonzero deletion changes at most e answers. After those queries use that altered tape's truthful answers at its first divergence and throughout the remainder. The target can mimic them with at most e lies if depth is at most m+e−1, since the first divergence occurs at query m or later. This is why the extra e reads cannot be avoided by changing the adaptation strategy. The result is finite and does not prove the binary row event in Gilbreath's conjecture.
