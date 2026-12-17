# Exact error and erasure cost of testing the quartic alias switch

[Euler's eight-intercept certificate](https://github.com/eliottcassidy2000/math/blob/86a2304ce85261fb83d4eaefa179ea7ddacd3d8e/research/gilbreath-quartic-alias-conflicts-eight-intercept-certificate.md) gives eight disjoint banks of fifteen intercept phases. In the standard normalized period 2145, let a query ask whether the marked palette fails at that intercept. Treat the 16 marks as hidden, allow up to e wrong binary replies and up to s visible erasures, and never query a phase twice. The goal is *membership only*, not recovery of all marks.

For integers e,s≥0 with 2e+s+1≤15 the exact worst-case budgets are
```
fixed:     8(2e+s+1)
adaptive:  8(e+1)+e+s .
```
For instance one incorrect reply costs 24 fixed or 17 feedback phases. The capacity condition is sharp: if 2e+s≥15 a legal marking and a single-owner obstruction can be made indistinguishable even with all 2145 phases. If instead separate raw phases mod 15015 are distinct physical probes, each bank has 105 copies and the condition uses 105 in place of 15; everything else is unchanged.

## Proof

In the failure-bit convention, every legal marking gives the all-zero word. For each owner there is a minimal illegal marking giving ones **exactly** at that owner's fifteen witnesses and zeros elsewhere. These sets are disjoint. Every illegal marking contains a minimal obstruction. A duplicated owner with a requested offset makes all phases in its witness set fail; two opposed requests make all phases in their owner witness sets fail. Monotonicity then guarantees that for any illegal marking at least one entire bank has true answer one. These are the only properties needed. They do not assume that the rest of an illegal marking's reply word looks like disjoint all-zero/all-one blocks.

A fixed test needs distance at least 2e+s+1 from the valid word for each single-owner word (erase up to s differences and split the remaining differences between the two error budgets). Thus each of the eight disjoint banks needs at least 2e+s+1 phases. Reading exactly that many from each suffices by the same distance criterion.

For adaptive upper bound, scan each bank until e+1 un-erased zeros have been observed in that bank, or until e+1 ones have been observed in total. In the former case that bank is not an all-one bank; after all eight have been cleared accept. In the latter case reject, since no valid marking could generate these replies. Each bank has enough distinct phases for this rule even if all erasures and all contrary bits are spent in it. Before termination the total number of observed ones is at most e, except possibly the final rejection bit; when rejection occurs there is at least one unfinished bank and its zero count is at most e. Hence worst cost at most 8(e+1)+e+s.

For the adaptive lower bound, for e=0 erase the first s queries and answer zero thereafter. The zero transcript needs a non-erased query from every bank. For e≥1 again erase the first s queries. Follow the all-zero path until the next query would be the **last** of the eight banks to obtain e+1 non-erased zeros. No correct algorithm can have stopped sooner. Up to this next query, each other bank already has e+1 zeros and the last bank has e zeros. Now return ones on the next e queries addressed *to this bank*, including that next query; return zero elsewhere. Every such prefix is consistent both with the valid all-zero word (at most e lies) and with this bank's minimal obstruction (e earlier lies). At least one more non-erased query to that bank is needed. Queries in other places only increase the total. The lower bound is therefore 7(e+1)+(2e+1)+s, as claimed. If the algorithm queries outside all witness banks, the two witness words agree there and the argument still applies.

This is an adaptive read lower bound under a defined noise model, not a number of prime observations for Gilbreath. It uses the same disjoint-block idea as the [full-recovery frieze read budget](https://github.com/eliottcassidy2000/math/blob/6a155de444e1d444863e39044c0705639ef84b65/research/circulant-frieze-simplex-shell-locked-block-fault-budgets.md), but neither reads nor outputs the individual marks.
