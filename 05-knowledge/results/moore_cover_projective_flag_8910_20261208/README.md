# Eight, nine, ten: square-sum core, Moore covers, and a projective ternary flag

This builds on the [depth-two count stack](https://github.com/eliottcassidy2000/math/blob/8f9b2af6270138247fca001e196d0f7c81268cdc/05-knowledge/results/rule30_ternary_anchor_catalan_20261208/README.md), [square-sum reflection walks](https://github.com/eliottcassidy2000/math/commit/e34a31e05585719a17565c1ab8acc35c44db7054), [square-sum threshold](https://github.com/eliottcassidy2000/math/commit/cdd1d59640afc802a0ba9ae0ab3351b04564ea4f), and [Petersen's bypass cards](https://github.com/eliottcassidy2000/math/blob/d2798450abca42212375b0ad8f6a3f9e58028f58/05-knowledge/results/a5_tournament_relay_petersen_20261208/README.md).

## A single small graph exhibiting all three roles

The numbers 8,9,10 are not the sides of a right triangle: 8²+9²−10²=45. More generally the right-angle defect for an arithmetic progression (m−d,m,m+d) is m(m−4d), so the only integer right triangles in arithmetic progression are multiples of (3,4,5). There is nonetheless a literal joint occurrence. In the square-sum graph on 1,...,15, the path
    8,1,15,10,6,3,13,12,4,5,11,14,2,7,9
uses exactly the three target squares 9,16,25. Direct enumeration of candidate endpoint pairs for sums 4,9,16,25 gives exactly one extra edge: 1–3 from sum 4. That edge closes the pentagon (1,15,10,6,3,1). So 8 and 9 are the forced leaves, while 10 lies in the unique cyclic core, a degree-two Moore pentagon. The entire square-sum graph is not Moore. This also gives a second, different comparison with the ten-vertex Petersen graph, where pentagons coexist with cubic local geometry rather than a pair of hanging tails.

## What the covering degree can and cannot do

For a d-sheet cover of a cycle, follow one full turn while retaining the sheet address. It applies a permutation of the d sheets. An orbit of length h under that permutation gives one connected component C_(hm). Thus a connected cover is a single cycle C_(dm); for an odd base C_m it is again degree-two Moore exactly when d is odd. The case d=2 is either two odd cycles (identity wrap) or one even cycle (swap wrap), so d=3 is the least nontrivial connected Moore lift. In particular 9 is the first lift of the three-cycle by this degree. Its neighbors C8 and C10 miss their degree-two Moore bound by one; C10 is not Petersen. A genuinely cubic Moore graph on ten vertices is Petersen, with size 1+3+6 rather than a three-sheet cycle count.

In general the order of a valency-k diameter-D Moore graph is 1+k·sum_(i=0)^(D−1)(k−1)^i, hence 1 mod k. A cover preserves valency, so a d-sheet cover between two Moore graphs of that valency has d≡1 mod k. This gives the parity law at k=2 and rules out **both** two- and three-sheet Moore covers at k=3. It is only a necessary congruence in general, not an existence construction. See [Moore graphs and beyond](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/EJC/Surveys/ds14.pdf#page=5) for the standard degree–diameter background.

## The forbidden flag is the missing projective point

Let (E,X) be two bits with X≤E, so valid flags are 00,10,11 and 01 is prohibited. Translate by the missing word 01 with XOR. The valid words are now precisely the three nonzero vectors of F2², hence the three points of P1(F2), in the order 0,1,infinity. The prohibited word goes to [0:0], which does not represent a point. The Möbius map z↦1/(1−z) sends 0→1→infinity→0 over the Riemann sphere; reduce its determinant-one homogeneous matrix [[0,1],[-1,1]] mod two, and undo the translation to get the affine map 00→10→11→00, with the ghost 01 fixed. Put this 3-cycle on the wrap edge of C_m, and identity transports elsewhere, to obtain the connected Moore lift when m is odd. If the ghost is left in, it travels on a separate C_m, so the four-label lift splits as C_(3m) disjoint union C_m.

This statement is about labels: 00 is a permitted *report* (“ineligible”), not an attempt to apply a Möbius map to an actually undefined output. The omitted [0:0] really is undefined. Separately, arithmetic on the [projective line](https://dermenjian.com/teaching/unimanchester/course/20222/files/notes/MATH20222_notes_student_10.pdf#page=8) can produce [0:0], as in 0/0 or infinity−infinity. If defining output flags by “homogeneous output nonzero?” and “valid infinity?”, the latter requires the former. Using only “denominator zero?” would create a false 01 at [0:0]. Also the 3-cycle does not preserve the order 00<10<11: these labels cannot be retained as static eligibility rankings under a nontrivial connected wrap. The rule for transporting the frame is essential.

## The exact Collatz difference

At odd input 3, the two signed odd updates give 8 and 10, on the two sides of 9. The standard positive map sends 10→5→16→8, and 9 first reaches 10 after 13 unaccelerated steps. More generally, among 3n−1 and 3n+1 for odd n, one has v2=1 and the other v2≥2. Let E mean v2≥2 (permits another even step after the mandatory division) and X mean v2≥3. Then the flags as n runs through 1,3,5,7 mod 8 are:
    minus  00,11,00,10
    plus   10,00,11,00.
The forbidden 01 is now a literal nested valuation event. This is not the Moore sheet permutation. On the cover C_(3^(k+1))→C_(3^k), viewed as residues modulo powers of 3, the formal even map x↦x/2 relays the three sheet addresses bijectively, whereas x↦(3x+1)/2 sends the entire three-site fibre to one site upstairs. That follows because differences 3^k multiply to zero modulo 3^(k+1). Here we apply the two affine branches separately modulo odd moduli, not a claim that input parity descends to those moduli. A genuine cover retains a permutation of the addresses; the odd Collatz branch erases one address digit.

Run `node replay.js` for the affine transport, cycle lifts, square-sum witness and valuation/3-adic residue controls.
