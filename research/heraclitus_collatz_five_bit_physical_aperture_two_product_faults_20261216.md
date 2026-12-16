# A larger Collatz aperture realizes the five-bit fault bank

The [five-private-bit two-error budget](https://github.com/eliottcassidy2000/math/blob/926e5eb25f73d2cb972cdf7c562cc11c50b9644e/research/heraclitus_pythagorean_petersen_five_bit_merger_fault_budget_20261216.md) was an abstract design target. The [actual hidden-scale merger family](https://github.com/eliottcassidy2000/math/blob/8a84f86fba0cdec22cdedfa5b81c7cb62f00b99b/research/collatz-unknown-merger-scale-adaptive-bit-lower-bound.md) realizes that target on either signed rail, if the square radius is increased by \(O(\sqrt G)\) and the first scale is taken above the low product offsets. This corrects two errors **shared by entire product cells**, not just two independently erroneous bit positions in one cell.

Let \(G\) be the number of hidden scales. Choose the least \(u\) with \((u+1)(u+2)/2\ge8G\). Pick an even \(k_0\ge2\) with \(2^{k_0}>u^2+1\), and let the scales be \(k_0,k_0+12,\ldots,K=k_0+12(G-1)\). Set \(J=K+11\) and \(R=3\cdot2^J\), as in the common-radius construction. Omitting the earlier bands changes none of the congruences in that construction. For arbitrarily large allowed common radii of this form (by increasing \(k_0\)), the two possible orders in band \(k\) are \(m=R^2-d\) and \(m+12\cdot2^k\). Their central residues are \(d,d-12\cdot2^k\). Below bit \(k\) both central residues end in \(2^k-1\) on the plus rail and 1 on the minus rail. All comparisons are on genuine finite Collatz histories, with class zero versus two broken gaps, as in the source.

## A whole square shell of disjoint copies

Use the following product cells on the two rails, never using both a cell and its transpose as separate sites:
\[
 \begin{array}{ll}
 s=+1:&(R+a,R-c),\quad 0\le c\le a\le u,\\
 s=-1:&(R+a,R+b),\quad 0\le a\le b\le u.
 \end{array}
\]
Their products are \(P=R^2+qR+r\) with \(q\ge0\); \(r=-ac\in[-u^2,0]\) on plus and \(r=ab\in[0,u^2]\) on minus. In each family distinct values of \(q\) give disjoint product intervals, since \(R>2u^2\). At fixed \(q\), products are distinct because fixed sum and product specify an unordered pair, and the chosen pairs are unordered without repetition. Each rail therefore supplies \((u+1)(u+2)/2\) truly distinct product groups. They all lie in the square of radius \(R+u\).

At every chosen cell, both orders wrap exactly once. On plus the negative correction is at most \(u^2\), smaller than even the deficit \(d-12\cdot2^k\) of the larger order: the band's low nine value is at least 203. On minus the corrections are nonnegative. The upper product \((R+u)^2\) is below \(2m\) because \(d<R\) and \(R\) is large. Thus the two residues are the two central residues plus \(qR+r\). The \(qR\) term cannot change any bit below \(J\). On plus subtracting at most \(u^2<2^{k_0}\) from the low \(k\) bits \(2^k-1\) does not borrow into the active band. On minus adding at most \(u^2\) to the low word 1 does not carry into it. Consequently **every relevant bit in every hidden band is an exact copy of its value in the central cell**, across all the chosen product sites. In particular the old A-only, B-only, and common locator truth functions survive. The low-bit background for any queried band position is the same as in the central cell.

## Allocate independent faults, not merely different bits

Reserve eight distinct products per band, and reserve different products for different bands, even for queries a strategy may skip. Use three of them for copies of an A-only bit, two for copies of the B-only bit, and three for copies of a locator. Query at most one bit at its assigned product. Two wrong whole-product reports can now falsify at most two of the bit replies on any path, because every assigned product is different. The exact selected-bank strategies therefore give:
- nonadaptive: \(5G\) queries;
- adaptive: \(3G\) for \(G\ge3\), or 5 and 8 for \(G=1,2\).

This physically realizes the five-coordinate upgrade with additive aperture \(u=O(\sqrt G)\). In the original radius-\(R\) square all three class bits belong to one product and that fault model is not correctable even with one whole-product error. Here there are genuinely independent product sites, not transposed copies or rereadings. The lower bounds for the selected bank are exact; we do **not** claim the \(R+u\) aperture or its query budgets are optimal if arbitrary other cells and bits are allowed.

An exact BigInt replay at G=1,2,3,5,10,20,40 checked 70,764 signed product/word cases: every product wraps once, all the bits in the displayed bands match the central residues, the lifted merger congruences hold, and none of the assigned product sites coincide.
