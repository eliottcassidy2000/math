# Recursive generating functions organized by the information they actually read

The [window-transfer and hidden-line packet](../metagraph_window_memory_and_hidden_lines_20261207/README.md) distinguishes frame memory from merged wiring. Here that separation gives two reusable recurrences: one for joint window colors and one for ordinary, self-converse, and merged class counts. Neither treats a class name alone as a streaming state.

## 1. Fixed window width: factor out the bits that cannot change the reading

Let N=w+r−1 positions carry their directed Hamiltonian frame. Count blue windows of width w≥4 among the r contiguous windows. At chord distance d, a window reads a palindrome of length L=w−d. Thus every chord on distance d≥w−1 is irrelevant (length at most 1). The number of these unobserved bits is binom(r+1,2). The active distances are d=2,…,w−2.

In each active strip replace its bits b_i by the initial bit and the adjacent differences g_i=b_i XOR b_(i+1). This is a bijective change of variables. The initial bit is another independent bit with no effect: complementing the entire strip changes no reflected equality. The relevant memory for one new window is only the previous L−2 differences. Together the active strips require at most
    S=Σ(L−2)=binom(w−3,2) bits.
There is an exact optimality statement for the **labelled reflection defects** under this difference-input convention. For a strip, the outermost defect is the XOR of its current L−1 differences. Two distinct old memories under the same future input have unequal outermost defects at some future step: after all but the last differing stored bit has been shifted out, its contribution is alone. Therefore no two old memories can be identified if all labelled defects have to be predicted. This does not claim minimality for the single unlabelled blue/black bit; width six below compresses more for that coarser observation.

Construct M_w(y): from every memory state append one new difference to each active strip; shift their memories, and contribute weight y if the resulting window is blue, 1 otherwise. Sum weights of all inputs with the same destination. The invariant test is that the cumulative-XOR list of L bits is palindromic (its first bit may be set to zero). The exact polynomial is
    Σ_frames y^(# blue width-w windows)
      = 2^[binom(r+1,2)+w−3] · 1ᵀ M_w(y)^r 1.
The row/column vectors of ones sum all initial memories and final states. Every omitted bit is accounted for, exactly once. Once the explicit free factor is stripped, the recurrence in r has rational generating function by the [transfer-matrix method](https://assets.cambridge.org/9781107602625/frontmatter/9781107602625_frontmatter.pdf); equivalently uniform probabilities use
    G_w(z,y)=πᵀ(I−zM_w(y)/2^(w−3))^(-1)1
with π uniform on the memory states. The ordinary raw count series at y=1 is not rational, because the trivial factor alone grows superexponentially. Rationality pertains to the retained information, not to the forgotten labels.

### Second exact computation: the graph of equality constraints

For a subset J of windows, put every reflected equality from every window in J on its appropriate distance strip. If e_d is the number of bits and c_d(J) the number of connected components of that graph (including isolated vertices), the probability all those windows are blue is 2^(−Σ_d(e_d−c_d(J))). Expand y^B=Π_windows(1+(y−1)·1_blue) to obtain an independent subset formula for the whole polynomial. To get the globally blue sector, also impose reflection of the entire frame in each strip. Calling the two raw polynomials P and P_pal, the window-count polynomial for literal lines is P/2, for blue literal lines P_pal/2, and for pairs of reflected black lines (P−P_pal)/4. The longest chord remains free for color. These quotients retain parallel lines; they do not identify distinct occupied pairs of merged nodes.

## 2. Two independent blues, then a geometric survival law

For a fixed w let p=2^(−Σ_{L=2,…,w−2} floor(L/2)) and let q=2^(−(w−3)). If A_j is the probability the first j windows are all blue, the two-palindrome proof in the previous packet yields
    A_0=1, A_1=p, and A_j=p²q^(j−2) for j≥2.
Indeed for two or more windows each even-L strip is constant and each odd-L strip has two parity bits. For precisely two windows the rank of those tests is twice the one-window rank. Each further window introduces exactly one tested bit per active strip. Therefore adjacent colors are independent at *every* fixed width, but three consecutive blues are positively correlated relative to p³ at w≥6 (q>p). The run generating function is
    1+p z+(p²z²)/(1−qz).
In the stationary strip model, the probability of a maximal positive blue run of length j starting just after a specified black is A_j−2A_(j+1)+A_(j+2), before conditioning on that black. In particular for j≥2 it is p²(1−q)²q^(j−2); the two surrounding black tests do not add two new memory coordinates.

At width four all successive blue bits are independent with p=1/2. At width five the active length-three strip tests equality of successive differences, whose XORs are independent inputs under one more initial-bit change of coordinates. The other active strip is already independent; the blue bits therefore are independent with p=1/4.

At width six two strips give independent fair success tests per step. Integrating them replaces y by α=(3+y)/4 on success of the length-four strip. For that strip a blue test says its three differences are (a,0,a). With state equal to the last two differences, the rows for 01 and 11 are identical. Merge them to get states 00, {01,11}, 10; the normalized weighted matrix and initial law are
    P = (1/2) [[α,1,0],[0,1,1],[1,α,0]],    π=(1/4,1/2,1/4).
The explicit generating function is
    G_6(z,y) =
    [1+(1−α) z/4+(1−α)(α+3) z²/16]
    /[1−(1+α) z/2+(α²−1) z³/8].
The cubic is the determinant of I−zP; the numerator follows from coefficients 1, (α+3)/4, and ((α+3)/4)². This is an exact law for the whole count distribution, not a recurrence guessed from initial values.

The open end of a hidden black line (longest bit forward) provides a second compact series across all orders. In the convention with one representative per reflected pair, give its partner's triangle-count change the Laurent weight v^Δ. At n≥4 the stripe transfer from the window packet gives weight sum v(v+v⁻¹)^(n−4). Thus the order/count-drift series is v/[1−z(v+v⁻¹)], with powers indexed by n−4. This is an edge statistic even after assigning endpoint classes, not a class-pair deduplication formula.

## 3. What is free for colors but indispensable for other readings

All proper contiguous windows of a framed transitive tournament are unchanged if its single longest comparison is reversed. Both frames are blue, but the second tournament is strong and has 1+2^(N−2) Hamiltonian paths instead of one. The only nontrivial odd cycles use the reversed edge and an odd-sized subset of its N−2 middle vertices: there are 2^(N−3) such cycles, no two can coexist, and each contributes two to the path count. Thus even the complete proper-window color/bit record must recover that one unconstrained comparison before reading Hamiltonian counts or endpoint classes. It is effortless only relative to the chosen observable.

## 4. A corresponding recursion for A000568 and its converse quotients

The inherited Burnside enumeration counts fixed tournaments over permutation cycle types. If the permutation preserves arrows, all its cycles must be odd: a half-turn on any even cycle swaps a pair. If it reverses all arrows, its cycles must have lengths 2 mod 4 except possibly one singleton. An odd cycle of length at least three forces a full odd return on its own pairs; two fixed vertices force an impossible reversal. On an even cycle, swapping an antipodal pair requires an odd half-turn. Conversely these conditions suffice: on each orbit of unordered pairs choose one orientation; the return is consistent, including for cross-cycle pairs where the least common multiple is even when at least one cycle is even. The exponent for the number of free choices is Σ floor(l/2) over internal strips of cycles of length l, plus Σ gcd(l,s) over pairs of different cycles, whether preserving or reversing in the allowable cases.

Build types in nondecreasing length. Keep multiplicities c_l for the stabilizer weights, or equivalently the divisor inventory D_j=Σ_(j|l)c_l. On appending l the exponent gain is
    floor(l/2)+Σ_(j|l) φ(j)D_j,
by gcd(s,l)=Σ_(j|s,l)φ(j). Increment D_j for every j|l; multiply the Burnside weight by 2^gain/[l(c_l+1)]. Sum the weights at total size N, starting from weight 1. The preserving inventory yields a_N=A000568. The reversing inventory yields s_N, the self-converse count: each self-converse class contributes N! reversing pairs (labelled tournament, anti-isomorphism), and any other class contributes zero. Merged nodes number (a_N+s_N)/2. Checks through nine give a_9=191536, s_9=2752, and 97144 merged nodes, consistent with the atlas.

This is another operation-relative memory variable. For the *orientation multiplier* of an extension, only the divisor coordinates dividing the incoming allowed lengths are read. Coordinates not read by any future allowed length can be dropped from that multiplier; multiplicity/stabilizer information for lengths still allowed must be kept. For the unrestricted preserving case, equality of all future odd-cycle multiplier probes implies equality of the old divisor inventories by divisor inversion. This enumeration counts class totals but does not tell which classes share an edge.

[Exact replay](replay-gf.js): exhaustive width/size frame counts through seven, cubic and run checks at width six, and both Burnside inventories through nine.
