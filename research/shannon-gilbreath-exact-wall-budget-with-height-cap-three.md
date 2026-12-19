# Exact active-wall budget for bulk heights 1, 2 and 3

[Hadamard's deterministic excess budget](https://github.com/eliottcassidy2000/math/blob/64060070b7f110b083454ac3fb2ae6453af1ebf1/research/hadamard-gilbreath-sharp-active-clock-wall-budget.md) bounds the bad post-update reads of the odd wall by the sum of hot excesses. At the first nontrivial height cap the exact worst ordering is simpler and can be much smaller. Remove zeros (they hold the wall), start at A=1, and suppose the multiset of positive drivers contains u ones, v twos and w threes. The exact maximum number of active reads with A>1, over all orders, is
```
ceil(w/2),                                            u=v=0;
w + min(v+min(w,u), floor((v+u+1)/2)),                 otherwise.
```
For example n twos sustain only ceil(n/2) bad reads, not n. With n threes and n ones the full 2n can be attained on the active clock only if enough resets are available; the formula, for n≥1, gives n+floor((n+1)/2). Sequence ordering matters.

**Proof.** Normalize R=(A−1)/2, so R' = max(R−b,b−R−1). In states 0,1,2, the next-state lists at inputs 1,2,3 are respectively (0,0,1), (1,0,0), (2,1,0); each list denotes the images of states 0,1,2. A bad 1 must come immediately after a bad 3 has moved 0→2, so these form distinct bridges 31. Let t count such bridges, and x count bad 2s, necessarily 0→1. These are precisely the t+x entrances into state 1 from excursions starting at zero. Between consecutive such entrances, state 1 must have exited by 1 or 2 (3 loops at 1). The exits use none of the t bad ones or x bad twos. Thus
```
t≤min(u,w), x≤v, and t+x−1≤(u−t)+(v−x).
```
At most w threes are bad. This proves the upper bound. If only threes occur, the wall alternates 0↔2 and gives the separate formula.

To attain the main formula put y=min(v+min(w,u),floor((u+v+1)/2)), choose t=min(y,u,w) and x=y−t. If y=0 in the main case, there are only ones. Otherwise make y excursions from 0 to 1, namely x copies of the starter 2 and t copies of the starter 31. Put all w−t remaining threes immediately after any one starter, where they are cost-carrying 1→1 loops. Between starters use a leftover 1 or 2 to reset; there are at least y−1 of them since 2y≤u+v+1. After the last starter and the loops, put all unused ones and twos at the end. This already attains w+y bad reads; the upper bound excludes any surplus. A small exact dynamic program agrees for all 4,096 triples with each count between 0 and 15.

The [anchored growing wheel model](https://github.com/eliottcassidy2000/math/blob/f98819d7a8576c8b75fb8aadd8ea696e005809cc/research/littlewood-gilbreath-growing-wheel-anchored-model.md) makes bulk height eventually cool in a stochastic model. This calculation instead shows that even a specified small hot-height histogram is not itself a wall statistic. The [one-splice obstruction](https://github.com/eliottcassidy2000/math/blob/5c8947d9d6538cd7cdbb3084c526d8e7ecc118d7/research/shannon-gilbreath-one-broken-adjacency-unbounded-apex.md) allows large actual gap inputs and is separate. Restricting actual prime-past drivers to this cap, or proving the resulting bound strong enough for prime-2, is not asserted.
