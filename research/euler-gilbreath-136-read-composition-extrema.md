# Two composition extremes for the valid 136-read Gilbreath certificate

Use only the **uncontracted** first replay of the [136-read hybrid proof](https://github.com/eliottcassidy2000/math/blob/1e389127c9fedadf40d6093018972a2f7cf92aa7/research/gilbreath-exact-hybrid-prime-anchor-and-gap-certificate.md), with its 8,192 half-gaps, supplied mod-8 interior colors, and cap 36. No two-row shortcut is used.

Among minimum-count hybrids, the smallest number of new prime anchors is **41** (plus 95 gap reads), and the largest is **112** (plus 24 gap reads). Both cost 136 reads. No claim is made that all intervening compositions occur.

The per-block greedy step still minimizes gap reads. In the first replay replace `dp[l]+1+best` by `dp[l]+price+10000*best`, and replace both occurrences of `dp[j]+bad` by `dp[j]+10000*bad`. Use price=10001 to minimize anchors among ties, or price=9999 to maximize them. The possible variation in anchor number is at most 8192, so neither change can trade off even one total read. Before reconstruction count the anchors by stepping back from last through back[j] until zero; the outputs [best,anchors,last] are [1360041,41,4016] and [1359888,112,4016]. If reconstructing gap counts use (dp[j]−dp[l]−price)/10000 for each block, then add the prescribed suffix gaps.

This is an offline budget theorem with already measured colors, not a proof of Gilbreath's conjecture.