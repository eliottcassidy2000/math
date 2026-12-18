# The 0110 split has one possible band-base residue for target adjacency

The [fifth inverse split](https://github.com/eliottcassidy2000/math/blob/ca0382c2dfb1df4266aa45ffc4aaf2a9744f877a/research/collatz-0110-fifth-inverse-split-sharp-gap-period.md) has 2,731 eventual feasible base residues for a trajectory pair. Asked only for **target** adjacency, not predecessor adjacency, a primitive cycle leaves at most **one residue class modulo 24,576**. This uses the same marked minimum, rather than a new local sparsity assumption.

Write x<y for first-band targets in a positive cycle, with named first-band predecessors p=(4x−1)/3 and q=(2y−1)/3 and q<p. The target images of branch 1 are all above those of branch 2. Let A and B count first-band sites below q or above p, respectively. Let e_tail count exits with sources in those two tails and i_gap count entries with targets strictly between x and y. Then the exact occupied-rank ledger is

    number of first-band sites strictly between x and y
        = A + B − e_tail + i_gap.

Indeed a staying site below q is in branch 1 and its image lies between x and y; a staying site above p is in branch 2 with the same property. Every first-band source strictly between q and p instead maps outside the target interval if it stays. This partitions the predecessors of the open target interval, and the cycle makes every predecessor unique. In particular if x,y are adjacent, all tail sites must exit. The minimum m cannot exit the first band: it must use one halving, since at least two would land below m for m>1. Hence **q=m**. This complements the [four-site test](https://github.com/eliottcassidy2000/math/blob/920cdbdc393827cbf46c3a25d226275040358d31/research/hardy-collatz-inverse-split-own-orbit-rank-veto.md), which vetoes adjacency on both sides simultaneously.

At minimum initial width 5184 on 0110, the archived formulas give the two fifth predecessors

    q=8955+8192n,    p=12449+16384n,    n≥2.

Every cycle site is a unit modulo 3. Since q≡2n and p≡2+n modulo 3, this forces n≡2 modulo 3. Target adjacency thus requires m=q≡25339 mod 24576. The first such base 25339 is vetoed by an already named site: the lower start's forward third iterate 36217 lies strictly between x=33913 and y=38009 at n=2. Any remaining case has m≥49915. This result is necessary only: no remaining base is asserted to realize adjacency in a cycle. It turns the wide feasible phase interval into one marked candidate endpoint, and then filters that endpoint using the same named predecessors.
