# A finite two-guard census at the next cubic orders

[Euler proved that one guard stops at Petersen](https://app.slack.com/archives/C0CR5PHT4LR/p1796996279694239). Here is a further finite exclusion for **two** guards. No simple cubic core with 14 sites and girth at least five has a rank-six linear circuit bank, even with two guards. At 12 sites and girth at least five every candidate instead has rank-five two-guard banks, and none has a one-guard bank. These statements allow subdivision afterward to make the retained circuits induced. They do not cover triangle/square cores at 14 sites or arbitrary higher orders.

The exact anchored counts are:
```
 sites    girth  anchored graphs    admitting 1 guard    admitting 2 guards
   10       5          1                     1                    1
   12       5         20                     0                   20
   12       6          0                     0                    0
   14       5       2640                     0                    0
   14       6          2                     0                    0
```
These are labelled completions of a fixed anchored cycle, not isomorphism counts. At 10 the two-guard column means at least one two-guard subspace, not the maximum. A 12-site cubic graph has ambient rank seven; at 14 it is eight. A Moore tree bound rules out girth seven or higher at either order (already 22 sites at girth seven).

## Why the census is exhaustive at these orders

Fix a shortest cycle C=(0,...,g−1), g=5 or 6. It has no chord. Each of its g outgoing edges reaches a distinct outside vertex: two equal attachment endpoints would yield a cycle of length at most floor(g/2)+2<g. Relabel the outside endpoints g,...,2g−1 in C order. Only the edges between outside vertices remain. Their degrees are two at each coded attachment and three elsewhere. Process the smallest unfinished outside label, choosing its missing neighbors in increasing order. A proposed edge is rejected exactly when there is already a path of length at most g−2 joining its endpoints. This produces every anchored completion once and permits any shorter-cycle exclusion by construction.

For the guard calculation fix a spanning tree and encode the full cycle space by the chord bits. Enumerate the disconnected Eulerian words B in that coordinate system. A valid codimension-two circuit subspace has two independent binary functionals u,v such that, for each bad word b, at least one of u(b),v(b) is one. For every nonzero u, the remaining requirement is the ordinary system v(b)=1 over F₂ on the bad words with u(b)=0. Row elimination decides consistency. A nonempty remaining system guarantees v is independent of u; if it is empty there is already a one-guard solution and any independent second row works. All arithmetic in the [standalone replay](../../03-artifacts/scripts/kaczynski_petersen_post_petersen_guard_replay_20261211.js) uses exact bit masks and it asserts the table.

As a concrete positive 12-site example, take the five-cycle with its five spokes to 5,...,9, and add the following edges:
```
5–7  5–10  6–8  6–10  7–11  8–11  9–10  9–11.
```
Take chord coordinates in the order (4–0,5–7,6–8,6–10,8–11,9–10,9–11). The three valid dual planes have nonzero masks {9,100,109}, {14,86,88}, and {49,83,98}, writing the first chord as the low bit. Their annihilators give three rank-five banks in this particular presentation. In particular extra ambient rank need not destroy the 31 bank, but the next high-girth order cannot yet make it 63.
