# An infinite two-target construction from \(23+4m\)

The [signed fork target](https://github.com/eliottcassidy2000/math/commit/17b4acc601abec82ffdec96471962a7e186c8996) asks for a center \(23+4m\) and targets \(23+6m,25+6m\). Here are (i) a fixed-length constructive infinite family and (ii) exact finite-frontier routes for every \(0\le m\le97\). No all-parameter claim is made.

## Which earlier tricks transfer

The [unequal Golay/23 chains](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_h23_golay_chains_20261124/UNEQUAL-CHAINS.md) taught that the powers-of-two scale and the constant term should be kept separate; even swapping the two chain lengths can alter the offset. The [A002061 paired construction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/a002061_minimal_tournaments_20261203/PAIRED.md) showed that one can lengthen an unedited region while keeping the physical changes in a bounded bank. The [sevenfold lift](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/h23_sevenfold_flip_return_20261130/LIFT.md) warned that matching counts does not constitute a marked transfer. The [birth-band work](https://github.com/eliottcassidy2000/math/commit/b21267862b904f06c780d23cd28564d760f316c3) taught that a short route may need a nonminimal intermediate or a deliberate excursion. The present construction keeps a transitive chain protected, pumps one gap, solves the endpoint coefficients by divisor matching, and lists the precise flips.

## An affine counting formula for a pumped comparison word

Take a transitive chain and a single apex. Write a 1 at a chain vertex if the apex beats it. Every directed odd cycle meets the apex, so \(H=1+2\#\{\text{directed odd cycles}\}\) by [Grinberg–Stanley](https://arxiv.org/abs/2307.05569). On scanning a prefix with binary value \(z\), appending 1 changes the state to \((2z+1,H)\); appending 0 changes it to \((2z,H+2\lceil z/2\rceil)\). Indeed eligible chain subsequences start at a 1. Their odd and even positive-length counts \(o,e\) satisfy \(o+e=z,\ o-e=z\bmod2\): appending bit b sends them to \((o+e+b,o+e)\). A 0 closes exactly the cycles arising from odd eligible prefixes.

Now put \(P0^kW\), \(k\ge1\), where \(P,W\) are fixed boundary words. Set \(z=\operatorname{value}_2(P)\), \(b=1+\sum_{j\ge1:W_j=0}2^{j-1}\) (j counted from the left). Then
\[
H(P0^kW)= (zb)2^k+C,\qquad
C=H(P)-z+(z\bmod2)+H(W)-1.
\]
The first zero in the gap accounts for the parity correction; later zeros in the gap give the geometric sum. When scanning W the inherited prefix is even and every subsequent shift gives an extra \(2^{j-1}z2^k\) at its zero slots. Leading zeros of P and terminal ones of W are neutral. This lets different endpoint factorizations be placed on a single roster.

## Exact endless family with short routes

Use \(m=9945\cdot2^k+5\), \(k\ge1\). The common chain has 8 prefix comparisons (P), the k central zero comparisons, and 9 suffix comparisons (S). Including the apex, the order is \(k+18\).

| Role | Prefix P | Suffix S | (z,b) | H |
|---|---|---|---|---|
| center | 10101010 | 011010001 | (170,234) | \(39780\cdot2^k+43\) |
| lower | 10000111 | 011000100 | (135,442) | \(59670\cdot2^k+53\) |
| upper | 10011001 | 010111100 | (153,390) | \(59670\cdot2^k+55\) |

Thus \(170\cdot234=39780=4\cdot9945\), and \(135\cdot442=153\cdot390=59670=6\cdot9945\). The two constants differ by precisely two, not just modulo a target divisor.

- Lower route in seven flips: \(S_5,P_5,S_9,P_3,P_6,P_8,S_7\).
  Its successive (slope, constant) pairs, including endpoints, are
  \((39780,43),(42500,41),(40500,53),(81972,149),(65780,159),(67804,141),(68310,73),(59670,53)\).
- Upper route in nine flips: \(S_3,P_7,S_9,P_3,P_4,P_8,S_4,S_6,S_7\).
  The pairs are \((39780,43),(40460,15),(39984,57),(82992,129),(67184,133),(75088,127),(75582,51),(74358,79),(69462,75),(59670,55)\).

Every flip is an actual apex comparison (positions one-based); no core arc and no inserted central bit changes. Neither route drops below its center. They do overshoot the target; the exact caps are \(81972\cdot2^k+149\) and \(82992\cdot2^k+129\). These are route certificates, not minimum caps over all constructions. At k=1, \(m=19895\), the heights are 79603,119393,119395. This proves simultaneous prescribed-height transport at unbounded sizes, but the family is logarithmically sparse, not a cover of all m.

The search method fixes desired affine triples first, indexes possible templates by the pair \((zb,C)\), and joins endpoints with two distinct divisor splits at the common target slope. It then searches flip orders through boundary-bit differences. This can be reused with other local tournament cores or several growing intervals; the open condition is a library that covers all absolute center parameters, not merely all local gains.

## Finite cap versus length

Use the ordered-partition canonicalizer and exact mutation adjacency in the [return-tree replay](https://github.com/eliottcassidy2000/math/blob/80172b7269e6a9a710a9a82d8a684a0890466566/05-knowledge/results/chanpak_optimal_return_trees_around_21_20261205/replay.js). Seed each breadth-first search with all smallest classes at the center, and stop when hitting any smallest target class. Intermediate order at most eight, height floor 23. For \(0\le m\le97\), all 196 requests succeed, treating the two lanes independently.
- Minimizing cap first, the cap equals the target except \(m=2\), lower target 35, cap 37. At those minimum caps, lengths 0,1,2,3,4,5 occur \(1,94,85,12,3,1\) times.
- If allowed to overshoot, every request has a route of at most three moves (exact lengths 0,1,2,3: \(1,94,86,15\)). In the four cases where the minimum cap takes more than three moves, the smallest cap that allows three moves is \(35:41,\ 41:53,\ 43:45,\ 85:225\).
- For example \(31\to29\to23\to37\to27\to35\) takes five steps at cap 37, while \(31\to23\to41\to35\) takes three. Intermediate repeated heights in the receipts need not mean repeated boards.
- The last pair is \(411\to605,607\) at \(m=97\). The experiment gives literal routes, not new global coverage beyond the finite order-eight spectrum.

The [Chan–Pak conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) remains open. For a proof one must replace the sparse selector \(9945\cdot2^k+5\) by a full center cover or a different induction.
