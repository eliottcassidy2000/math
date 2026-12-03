# One common left tournament supplies both a prime and its septuple

**PROVED.** There are five explicit small right tournaments, independent of \(k\), which for every integer \(k\ge1\) realize the ordinary Hamiltonian-path counts
\[
       p_k-2\longrightarrow p_k,qquad
       7p_k-14\longrightarrow7p_k-12\longrightarrow7p_k,
       \qquad p_k=160\cdot2^k+153.
\]
Five fixed positive Pollock rows on each host synchronize all the indicated endpoints at \(k=4,10,27\). In each example the *final* upper repair uses **six actual flips** and gives a specified original marked vertex one extra directed pentagon. These examples include two twin-prime pairs. All five ordinary stages exist for every \(k\); the quantifier on primality and on the marked five-row realizations is different.

The inherited [27-flip repair](../growing_abc_prime_repair_20261203/REPAIR.md) preserved its own five specified marks at one prescribed Fermat pair. The [one-return-arc join formula in THM-4866](../../../01-canon/theorems/THM-4866-single-cycle-floor-bottom-band-uniquely-hamiltonian-one-arc-lorentzian-joins-and-crevasses.md) and [the previous Fermat port construction](../five_site_fermat_lifts_20261203/LIFTS.md) give the mechanism. Here both heights use the **same variable left factor**, so the septuple relation is an identity in the left profile. Five-row sums need a separate integer calibration.

## The five right factors and the exact boundary

For a rooted tournament \(A\) write \(h\) for its full Hamiltonian-path count, \(e\) for the number ending at the root \(a\), and \(R=\sum_{a\in Y}s_a(A[Y])H(A-Y)\), with \(s_a\) counting paths starting at \(a\) and \(H(\varnothing)=1\). Join \(A\) to the dual of a rooted board \(B\), orienting all arcs forward except the one from the right root back to \(a\). Splitting spanning paths at this unique return arc gives \(H=h h_B+R R_B-e e_B\). Use the boards below in local labels starting at 0. Each tuple is the list of outgoing vertex masks on the right **before dualizing**, and each right root is vertex 0.

| Stage | Right board | \((h_B,R_B,e_B)\) | Paths from the right root on 1,2,3,4 vertices before dualizing |
|---|---|---|---|
| Lower start | (56,109,121,32,10,80,25) | (55,105,9) | (1,3,5,11) |
| Lower finish | (112,109,105,97,14,80,16) | (51,109,7) | (1,3,6,16) |
| Upper start | (38,68,176,151,227,202,13,67) | (455,665,63) | (1,3,9,25) |
| Upper intermediate | (112,197,177,151,226,202,12,65) | (481,639,61) | (1,3,10,27) |
| Upper finish | (112,5,225,23,230,202,10,75) | (465,655,49) | (1,3,11,26) |

The upper-minus-seven-times-lower defects at the start and finish are exactly \(70(h-R)\) and \(108(h-R)\), respectively. The lower step is \(4(R-h)+2e\); the two upper steps are \(26(h-R)+2e\) and \(16(R-h)+12e\). Therefore **for these specific ports** the exact septuple endpoints hold precisely when \(h=R\); the stated step sizes then hold precisely when \(e=1\).

To produce a common left factor, take the transitive chain \(w=0,1,\dots,k\), smaller beating larger. Adjoin a root \(a\) that beats only \(w\). There is exactly one spanning path ending at \(a\). All other paths place \(a\) immediately before \(w\); the subset of \(1,\ldots,k\) appearing before \(a\) is arbitrary, with both parts forced into chain order. This gives \(h=2^k+1\). In the formula for \(R\), the root can start its path alone or followed by \(w\) and any subset of the remaining chain. Every complement has one path, giving \(R=2^k+1\) as well. Substitution proves the five-stage identity with unbounded, distinct heights.

**A rooted pentagon survives all three steps.** Following the [original Fermat repair, §The two core flips and the unit pentagon](../growing_abc_prime_repair_20261203/REPAIR.md), a rooted pentagon is a simple directed five-cycle containing the designated vertex, counted once up to cyclic rotation. Starting the ordered traversal at that vertex counts it exactly once; all five labels must be distinct. The pentagons through \(w\) internal to the left board number \(\binom k3\), since they must use \(a\to w\) and three increasing chain vertices. Every mixed pentagon uses the unique return arc. A left segment containing \(a,w\) and \(i\) further chain vertices, \(0\le i\le2\), has \(\binom ki\) choices; the right segment supplies its rooted prefix on \(3-i\) vertices in the dual coordinates. Thus at each stage the number through \(w\) is
\[
 c(w)=\binom{k+1}{3}+3k+s_3,
       \qquad s_3=5,6\ ;\ 9,10,11.
\]
At \(k=4\) these actual directed pentagon counts are **27, 28** and **31, 32, 33**. In particular identical unit pentagon increments accompany the two different upper Hamiltonian increments. The two endpoint responses remain needed.

## Fixed positive marks and six final arc reversals

Write \(F(j)=(j^3-j)/6\), with row index \(j=1+d^+\). Append a transitive suffix below each core. Its vertex ranks range from one to the suffix length; all core ranks rise by that length. The suffix supplies a unique final segment to each Hamiltonian path, so the ordinary count is unchanged.

Every rank vector in the following table is in the order of the same physical marked labels within its own host. The lower board marks five fixed suffix vertices. On the upper board four are in the suffix and the fifth is the actual left vertex \(w\). In every case \(H=2\sum F(j)+1\) at all five displayed endpoints.

| \(k\) and lower heights | Lower mark indices, start → finish | Upper mark indices, start → intermediate → finish |
|---|---|---|
| 4: **2711 → 2713** | (5,6,9,13,17) → (2,4,10,13,17) | (3,5,13,20,36) → (3,9,14,19,36) → (4,9,14,19,36) |
| 10: **163991 → 163993** | (2,3,19,22,78) → (2,7,15,24,78) | (5,7,17,64,147) → (3,10,49,53,147) → (4,10,49,53,147) |
| 27: 21474836631 → **21474836633** | (4,26,221,307,4008) → (21,22,42,341,4008) | (3,12,99,473,7668) → (3,62,353,397,7668) → (4,62,353,397,7668) |

The upper heights are respectively (18977,18979,18991), (1147937,1147939,1147951), and (150323856417,150323856419,150323856431). The indicated primes are checked by trial division through their integer square roots. The lower start at \(k=27\) is divisible by nine. At \(k=4\), 2711 is exactly the nonsplit member of the previously verified [growing-ABC packet containing 211](../growing_abc_prime_repair_20261203/ABC.md). Every lower start in this family is 1 modulo 5; its finish is 3 modulo 5. Determining Fibonacci splitting at a new lower starting prime requires its own arithmetic test.

For a final upper rank \(J\) on \(w\), use a suffix of length \(J-k-9\), because \(w\) beats \(k\) chain vertices and eight right vertices. Assign the first four suffix labels the four indicated ranks, filling the other ranks with the unmarked labels in increasing order. This yields upper host orders 37, 148, 7669. During the final repair the only suffix reversal exchanges the marked rank-3 vertex with the unmarked rank-4 vertex. It changes one positive row from \(F(3)=4\) to \(F(4)=10\). The other five arc reversals, in right local coordinates **in the physical upper tournament**, are
\[
            6\to1,\quad7\to1,\quad4\to2,\quad2\to6,\quad7\to3.
\]
These six arcs work independently of \(k\) whenever such initial positive row indices are available. The earlier stages may use additional reversals to choose the requisite transitive rank order. The construction proves equality at the listed endpoints. It changes the prescribed hosts and calibrates their marks, so it gives no shorter route from the old Fermat board under its original constraints.

## A second construction works for an arbitrary left profile

The checker contains three further explicit rooted boards with profiles
\[
        (49,49,13),\quad(343,343,103),\quad(343,343,91).
\]
For **every** rooted left tournament with profile \((h,R,e)\) they produce a lower board of height \(p=49(h+R)-13e\) and upper boards of heights \(7p-12e,7p\). This follows by coordinatewise proportionality of the first and third profiles. When \(e=1\) this gives exactly the twelve-path repair even if \(h\ne R\). For the upper boards the length-one through length-four rooted prefix counts change from \((1,1,3,7)\) to \((1,1,4,12)\). Every outneighbor of the left root gains exactly one directed pentagon: it occurs once on a left segment of length two, the length-three right term rises by one, and only the left root itself can appear in a one-vertex left segment. Initial left pentagons and cycles within the right side do not change that difference.

The right boards in both constructions were found by searching rooted small tournament profiles and matching their coefficients, then choosing labels on the two upper ends. No completeness of that discovery search is used. The second construction at \(e=1\) only outputs \(p\equiv36\pmod{49}\). The first only outputs \(p\equiv153\pmod{160}\). Proving that a prescribed arbitrary prime admits suitable profiles, or that every member of the exponential family admits synchronized five positive rows, remains **OPEN**. The chosen index 27 and the 27 rooted pentagons at index 4 are exact in this model; neither conclusion uses a Collatz orbit.

Run `python3 -B -O repair_family.py`. It verifies the individual rooted profiles and all right arcs; independently counts the five complete cores and their five pentagon readouts at \(k=4\); constructs the labelled boards with the specified ranks at all three indices; and counts exactly six arc differences in each final upper edit. The infinite statement uses the closed left-profile proof above.
