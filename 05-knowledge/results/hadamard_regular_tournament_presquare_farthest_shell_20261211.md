# Exact farthest marked tournament immediately before every square budget

This combines the [circular defect budget](https://github.com/eliottcassidy2000/math/commit/377b9cffa4903e67bd672c128e029405e41f8264), the one-winding composition view, and the [second-shell distance result](https://github.com/eliottcassidy2000/math/commit/2553c808b43ce331135833cb046e275be1a76b90). It treats another infinite family of defect levels.

Fix odd n=2r+1, and take 1<=m<=r. Set L=2m−1 and E=m²−1. Let d be the least positive odd integer at least n/L. Then the largest Hamming distance from the consecutive-step regular clock in the *marked* E-shell is exactly

    m n − d.

For example E=3,8,15,24 use the least odd ceiling of n/3,n/5,n/7,n/9 respectively. This statement holds at every eligible odd order, not merely asymptotically.

**Bound.** Subtract L times the number D of marked arcs from their weighted budget nE. There are at most n arcs of each cheap cost 1,3,...,L−2. All costs above L contribute nonnegatively. Therefore

    nE − LD >= −n sum_{j=0}^{m-2}(L−(2j+1)) = −n m(m−1).

So D<=mn−n/L. Also nE and D have the same parity because all costs are odd. The difference mn−D must be odd, giving exactly the claimed bound.

**Construction.** In the odd-cost clock use every arc of length 1,3,...,L. This regular reversal has defect 1+3+...+L=m² and uses mn arcs. Choose any d positive odd lengths at most L summing to n. Such choices exist: the parity matches, d<=n<=Ld, and excess above d can be distributed in increments of two. Draw the one-winding directed tour through those successive lengths, then remove its marked arcs. Its vertices are distinct before closing since the lengths are positive and sum to n. Removing it preserves balance and costs exactly one unit of defect, proving the bound sharp.

**Extremizers within the cheap bank.** All such extremizers arise this way: their missing marks have total cost n and are balanced, hence form a single one-winding cycle. Their count in the cheap bank is exactly

    (n/d) [x^((Ld−n)/2)] (1+x+...+x^(m−1))^d.

The factor n/d changes from based compositions to unbased tours on labeled sites. If L divides n, there is no slack in the upper bound, so every extremizer in the full tournament belongs to the bank and fills all cheaper layers. Only an orbit of addition by L can be removed. There are exactly L choices. With nonzero slack, the displayed count is for bank-supported extremizers, not a claim that outside arcs are excluded.

This repair shows why the defect just before a square is easier than a generic defect: complementing in the full odd-layer bank reduces the shape constraint to one winding while keeping the edit count sharp. It is a marked statement; optimization over vertex relabelings is a different question.
