# Exact linear outer checks for arbitrary two-breakpoint tied seams

A seam with m lower breakpoints and two upper breakpoints gives monotone paths from (0,0) to (m,2) with axial or diagonal steps, as in [the 24-tile Ferrers atlas](https://github.com/eliottcassidy2000/math/blob/27240133a6600790e8d06e10fd77875122d0194b/research/mondrian-24-ferrers-contact-atlas-and-binary-read-budgets.md). Keep all variable physical contact bits, and allow h independent ternary height switches, each represented by the two exclusive contacts (neither on a tie). Additional reports are independent parities of physical contacts computed before corruption.

**Theorem.** For any m≥2 and h≥0, the least number r of extra linear bits that correct one wrong binary report anywhere is the smallest integer satisfying
`2^r − r − 1 ≥ m + 3 + 2h.`
It is also the least linear redundancy for two flagged erasures. In the original layout m=4,h=2 gives r=4, as in [Euler's explicit bank](https://github.com/eliottcassidy2000/math/blob/0ff151575fd535e0ea363eeec10c9364fb383af5/research/mondrian-ferrers-contact-outer-one-error-checks.md). Increasing m to 5 already forces five linear checks. No assertion of optimality among nonlinear checks is made in general.

**Contact conflict graph.** Put an edge on two contact labels iff two legal words differ in exactly those two bits. One-hot/absent states in two independent factors yield such an edge whenever both labels can toggle individually; every variable label here can. Thus the height labels join a clique K_(2h) to the seam graph. In the seam, write L_i=(i,0), M_i=(i,1), U_i=(i,2), ignoring endpoints. The L labels are independent: agreement outside the bottom row pins the first middle contact M_i. A path reaches it from L_i or L_(i−1), so among bottom contacts the two words can differ by at most one. Reflection handles U labels. Give one color to each M label, one to all L, and one to all U, for m+3 colors.

For sharpness the m+1 middle labels, L_1, and U_(m−1) form a clique.

* M_i and M_j with i+2 ≤ j can be chosen as optional intermediates of the disjoint diagonals (i,0)→(i+1,1) and (j−1,1)→(j,2). Untie just one diagonal at a time, choosing the indicated intermediate; the two paths differ at precisely the two labels. Adjacent M_i,M_(i+1) instead arise by exchanging the order of a vertical and a diagonal step between (i,0) and (i+1,2).
* For L_1 versus M_i, with i≥2 use L_1 as the optional intermediate on the first diagonal (0,0)→(1,1), and M_i on the second (i−1,1)→(i,2). For i=0 compare the two axial routes across the first square, and for i=1 exchange the axial-horizontal and diagonal steps between (0,0) and (2,1). Reflection handles U_(m−1) versus every M_i.
* L_1 versus U_(m−1) can be optional on the first and last diagonals of one path, respectively.

So both chromatic and clique numbers are m+3+2h. Every contact label has a single-bit toggle, obtained by resolving a suitable diagonal tie or a tied height switch. Its check column therefore needs weight ≥2, allowing precisely 2^r−r−1 colors. Two conflicting contacts need different columns, because their physical distance is two. Conversely assigning different eligible columns to different colors gives distance at least three: distance-one pairs gain at least two, distance-two pairs gain at least one. Distance-three pairs already suffice. This proves the theorem without using the geometric lengths.

For comparison, without ties the contact words all differ in at least two physical bits. A single extra bit still suffices for any m,h: Ferrers area parity plus the h switch signs flips on every distance-two pair. The jump comes from allowing ties, not from a change in the length arithmetic.
