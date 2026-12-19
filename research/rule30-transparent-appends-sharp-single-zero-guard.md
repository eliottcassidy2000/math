# One zero is the exact guard for both transparent Rule 30 appends

Combine the [spaced append](https://github.com/eliottcassidy2000/math/blob/da963c50ab693716a7a5245ae8bba849ff60643d/research/rule30-exact-half-distance-tape-and-center-transparent-seed-extension.md) and [adjacent domino](https://github.com/eliottcassidy2000/math/blob/d82d4ca7d687983cd781d097fadeda6adeef71d8/research/rule30-terminal-domino-center-transparent-append.md). For any finite seed with rightmost live site a, append a live cell at either j=a+1 or j=a+2. The output histories at **all sites ≤a** are unchanged exactly when the old bit at a−1 is zero. When a−1 is one, both appends first change the old endpoint a at time two. In particular the entire second family from the small-width scan is now proved: every finite seed {0,2,…,2k,2k+1} has exactly the center trace of {0}.

## Five-bit frame certificate

In the moving frame j+t, encode the sites r=−4,…,0 as increasing binary powers and use T(x)=x XOR ((x>>1) OR (x>>2)), well defined on this closed right register. No live cells lie farther to its right in this comparison. The competing initial registers are u and u XOR 16.
- For an adjacent append, u is one of 8,…,15: bit 3 is the old endpoint, bit 2 is the guard at a−1. Good states 8,9 lie in the previously identified four-cycle and good states 10 and 11 give the two new two-cycles:
      (10,26) → (13,21) → (10,26)
      (11,27) → (12,20) → (11,27).
  In all four good cases the difference is 16 at even times, 24 at odd times. Thus discrepancies are at relative site 0 or sites −1,0, and they cannot leak below the register (one step from −1 reaches no lower than −3).
- For a spaced append, u is one of 4,…,7, and good states 4,5 give the earlier two-cycles. The masks are 16 at even times and 28 at odd times; the discrepancy at odd times occupies −2,−1,0, and one more step from −2 is still in the register.
- In adjacent bad states u=12,13,14,15, two updates give mask 18, including bit 1 at relative index −3; its stationary position at t=2 is a. In spaced bad states u=6,7, two updates give mask 17, including bit 0 at relative index −4; again its stationary position at t=2 is a. In both cases the initial discrepancy is only at j and the time-one mask is 24 or 28 respectively, neither affecting sites ≤a.

This proves sharpness as a half-line statement. It does **not** exclude agreement of a single column farther left in the bad cases, or classify all center-equivalent seeds. Starting from 0, any number of spaced appends uses the guard repeatedly, and the last adjacent append now uses the same guard, proving the exact two staircase families.

The moving defect has only two support masks (phase marked), while the background has either two or four states. This is the mechanism from the archive's [marked seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [guarded addresses and hidden wrap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), and [finite versus persistent periods](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). The [center prizes](https://rule30prize.org/) remain open in this work.
