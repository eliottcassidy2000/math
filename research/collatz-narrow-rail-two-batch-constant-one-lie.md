# Two batches cost 2 sqrt(5N)+O(1) on the narrow consecutive Collatz rails

There are N=2G ordered boards, with alternating zero/two-break labels. A useful physical parity read is a threshold in this order. On the [literal factor-pair subsequences](https://github.com/eliottcassidy2000/math/blob/4b797375db04d99178d9c743646e6e7c72885af1/research/collatz-consecutive-merger-rail-factored-threshold-locators.md), each threshold has three distinct cells in the common narrow crop. [Full feedback and fixed banks](https://github.com/eliottcassidy2000/math/blob/2d00fcdc3df75e739b5fd06497d2bbf1b84a5c76/research/collatz-consecutive-rail-exact-one-lie-threshold-budgets.md) have orders log N and N, respectively. With one wrong reply, **two batches** have exact leading cost 2 sqrt(5N), even though the decoder only needs the alternate class, not the board.

Two batches means one fixed first bank, followed by a fixed second bank selected using all first replies. Each issued cell is counted and no cell is reread. In fact, writing Q_2(N) for the optimum on the rich threshold banks,
```
2 sqrt(5(N+1)) - 7 ≤ Q_2(N) ≤ min_{1≤K≤N} (K+5 ceil(N/K)-2).
```
The lower bound applies even if arbitrarily many copies of each cut are available. The upper bound needs only three copies per cut.

## Sharp leading lower bound: charging heavy separators does not help

Let the first batch contain b nonconstant reads, including repeated cuts. It partitions the N boards into h nonempty blocks. Write x_i for block i's size minus one, so each block has x_i internal cuts. Call a separator light if it was queried once, heavy if twice or more. On the honest first transcript for block i, every board in that block has one lie remaining. Hence every internal cut there needs three second-batch reads: its adjacent pair has opposite labels, so distance less than three admits a common corrupted suffix. Each immediately adjacent block across a light separator is also possible, with its lie already spent. Each internal cut of such a neighboring block needs one second-batch read. Ignoring costs at the separators only weakens the lower bound.

Remove all heavy separators, leaving s chains of blocks. In a chain of length j, if C is the maximum size of a second batch, every block obeys 3x_i+x_{i-1}+x_{i+1}≤C, omitting missing endpoints. Sum these inequalities. The sum of the x_i in that chain is at most (j+2/3)C/5, because the chain's two endpoint charges are at most C/3 each, even for a singleton chain counted twice. Consequently
```
N-h = sum x_i ≤ (h+s)C/5,     h+s ≤ b+2,     h≤b+1.
```
The second inequality counts at least one read per separator and one extra read per heavy separator. Thus 5(N-b-1)≤(b+2)C. Writing b+C≥(b+2)+5(N+1)/(b+2)-7 and using AM–GM proves the claimed bound. Constant first reads, if used, cannot invalidate the argument: an honest constant reply leaves every candidate's discrepancy status unchanged and only spends a read.

## Matching construction with three physical copies

Split the ordered boards into K balanced blocks of maximum size L=ceil(N/K). Read the K−1 separators once. If the first word is honest for block i, the feasible boards are that block (one lie left) and its neighbors (zero lies left). Read three times at each internal cut of block i, once at each internal cut of either neighbor, and twice more at each separator joining them. Within each block this pays the necessary Hamming distance. Across a central/neighbor boundary the two separator copies give distance two, which suffices because only the central board has a remaining lie. Between two neighbor blocks at least one separator copy suffices. Maximum second-batch cost is 5L−1.

If the first word is not the honest word of any block, every feasible board already used its lie. There are at most two feasible blocks: an invalid ordered threshold word can be repaired by flipping only one of its first inverted pair, so only those two repair choices need consideration. One true second read per internal cut of the feasible blocks, plus one live separator between them if necessary, identifies the board and costs at most 2L−1. At most three copies of any threshold were issued in total. This proves the upper bound and leading constant, and in fact locates the whole board. The literal geometry follows from the three-cell factor windows; no claim is made on arbitrary rail starts or on Collatz stopping times.
