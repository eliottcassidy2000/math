# Exact wheel-phase mass, and when fixed cuts still cannot locate a gap

Continue [Euler's marked input cuts](https://github.com/eliottcassidy2000/abstract-structures/blob/562f27463a2a1ee24e4b9484cd8c9eb7ba18da6d/cards/marked-ray-escape/gilbreath-address-recovery-from-cut-excess.md) and the [actual prime wheel alias](https://github.com/eliottcassidy2000/math/blob/fdacc8943a7c40fa59478551ed6740c1cba73994/research/gilbreath_exact_unpaid_apex_count_and_wheel_address_alias_20261214.md). A phase-resolved count can filter a specific prime wheel without enumerating the trial gaps. But even the full phase-resolved height distribution, plus any prescribed finite set of cut locations, can still miss the status of a marked input on integer driver words.

## Core transport without doubled endpoint corrections

For an integer fold word with sum S and ray map F(a), the tail is F(a)=a−S for a≥S. Take the half-open integer core 0≤a<S. For a wheel modulus q on the input half-gap, store
```
 C(h,r)=#{0≤a<S: F(a)=h, a=r mod q}.
```
On adding a driver d, its exact nonnegative update is
```
 C_next(h,r)=sum_{k≥0, |k−d|=h} C(k,r) + [1≤h≤d] [r=S+d−h mod q].
```
The old core stays in place and only its heights fold. The extension [S,S+d) was on the compulsory forward tail; it inserts one integer at each height d,d−1,…,1 with the displayed marked phase. In particular this formula counts the zero-height fiber only once. Summing entries with h>H and with allowed wheel phases gives the exact unpaid wheel count before excluding nonconsecutive prime candidates. Storage can be limited to occupied slots and a shift; at most (R+1)q slots are nonzero when the real excess radius is R.

For the known actual prime fixtures at old primes 130121 and 970961, the raw unpaid sets on the core are {3,9,13,19} and {5,9,13,19}. Their common old prime residue is 10001 mod 30030. For the first set all four p+2a are coprime to 30030. For the second, the new address 5 is excluded mod 3, leaving three. Thus enriching the **coarea by input phases**, not merely attaching the wheel phase of the old prime, really distinguishes this actual example. A permitted residue need not yield an immediate successor.

The same recurrence computes the joint wheel-and-cut query, not just its two marginals. For a fixed input window I=[A,B), store only addresses already in I. Keep the old transport and multiply the source term by [A≤S+d−h<B]. Thus interval bisection can be performed on a wheel-filtered population without treating the two restrictions as independent. Outside the final core a≥S, admissible hot addresses in any requested finite interval are counted directly by arithmetic progressions since F(a)=a−S.

## A permanence theorem for phase aliases under dilation

Suppose all drivers are multiples of L, and q divides L. Then the entire table C(h,r) is already determined by the unmarked continuous excess bands. This uses a scale mismatch, not a failure of the update.

Every affine piece has slope ±1 and intercept divisible by L; every kink and kink height is a multiple of L. At integer levels h not divisible by L, the upward and downward crossing counts on the full ray have sum N(h) and difference [F(0)<h]. The difference follows by orienting each crossing, since the far end lies above the level. All upward crossings have a≡h (mod q), all downward ones have a≡−h. Add these counts when the residue classes coincide. If h is a multiple of L, all integer preimages have a≡0 (mod q). Their total count is half the sum of the counts just below and just above plus [F(0)=h]/2: an interior turn contributes two on one side, a crossing one on each, and an endpoint one in total. At h=0 set the below count to zero. Finally subtract the one forward-tail address h+S at every level, obtaining the core table. The bands determine F(0) by their parity, and S by their excess mass; no input location is used.

Consequently, scale the two words (1,2,2) and (1,3,1) by any positive multiple L of q. They have the same C(h,r) for every h,r, yet at the common trial seed L their heights are respectively 0 and 2L. The result holds simultaneously for any prescribed finite collection of wheel moduli by taking their lcm. A complete residue profile is stronger than a single wheel mask but still is not a situated input mark.

## Why finitely many predetermined cuts need not repair it

For the two scaled words let F,G denote their ray maps, having common driver sum S. They already agree pointwise outside [0,S]. For a prescribed finite list of integer cuts choose a positive multiple D of q with D−S above the last cut, and prefix both words by the driver D. The two new maps F(|a−D|), G(|a−D|) agree everywhere before the last cut. On the whole ray they also have identical residue-height counts: their right branches copy the entire original ray under r↦D+r, and their left branches copy the original interval (0,D] under r↦D−r. The latter interval has equal phase-height counts because the omitted endpoint F(0)=G(0) and tails beyond S agree exactly. Their new core sums coincide, so the compulsory tail cancels as well. Subtracting the already identical early cut blocks shows the last half-open block also has identical residue-height counts. Yet the marked gap D+L distinguishes them. This is a counterexample for predetermined cut positions, **not** for Euler's adaptive address queries once cuts can be placed near the trial seed, and **not** a prime realization claim.

Checked direct core enumeration against the phase update on 4,000 seeded words; checked the scaled and cut aliases at 364 modulus–scale pairs (q=1,…,91 and L/q=1,…,4). The next prime-side test is to keep a cut around the actual successor corridor, and use the wheel-conditioned transport there; failing that, analyze which marked addresses survive and whether the remaining prime-gap reserve pays precisely those. No full Gilbreath proof follows.
