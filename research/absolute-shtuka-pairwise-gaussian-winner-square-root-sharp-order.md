# The largest pairwise-Gaussian winner quota has sharp square-root order

The [Farey example](./absolute-shtuka-pairwise-gaussian-farey-winner-law.md) attains order log n/n and gives a general O(n^(-1/2)) upper bound. The square-root order is actually sharp. With m=k² rivals plus one named score, k≥2, there are identical independent standard Gaussian pair laws and a named winner probability at least (k−1)/(2k²). This determines the order, not the sharp leading constant.

Work in uniform scores and write q=1/k. Take the marked score U uniform on (0,1), and call (1−q,1) the high interval. Draw the number K of high rivals by the following rule:
```
U low: K=k.
U high: K=0 or 2k, each with probability (k−1)/(2k);
        K=k with the remaining probability 1/k.
```
Given K choose a uniformly random K-subset of the m marked rivals. Give all rivals independent positions inside their assigned high or low intervals, conditional on their membership and U. Each rival is uniform conditional on U, since E[K|U]=k and k/m=q. Thus every pair involving U is independent.

The unconditional count has mean k and variance q·k²(1−1/k)=k−1=m q(1−q), exactly the binomial values. Exchangeability now gives P(i and j high)=E[K(K−1)]/[m(m−1)]=q² for distinct rivals, hence their high/low bits are independent. Conditional positions were independent and uniform in their bins, which upgrades this to full independence of every pair of rival scores. Applying the Gaussian quantile map preserves winners and yields the requested exact pair marginals.

Whenever U is high and K=0, U wins. This has probability q(k−1)/(2k). For arbitrary n take the next square number of rivals and discard the extra rival labels; the named winning probability cannot decrease, and pair laws are unchanged. Thus the liminf of √n times the largest quota is at least 1/2.

For completeness, set t=1−1/√m. If U wins and U≤t there are no rivals above t. Their count has mean m(1−t) and variance m t(1−t); Cantelli's inequality yields P(no such rival)≤t/[m(1−t)+t]. Adding P(U>t)=1−t gives an upper bound asymptotic to 2/√n. The construction uses pairwise independence to match only two count moments; alternation between count zero and twice its typical value sits specifically in the high marked bin, and that marked dependence is invisible to all individual pairs.
