# Two reciprocal clock windows are already NP-complete

**Status: PROVED**, in the same abstract exponent-clock model as [the three-pair reduction](riemann_three_reciprocal_clock_windows_np_20261210.md). This closes its two-pair question: the [one-pair signed graph algorithm](riemann_affine_trace_signed_clock_20261210.md) is the exact width threshold for the abstract decision problem. No hardness assertion for a fixed rational multiplier, structured real intervals, or Lonely Runner.

Each vertex i has an odd period D_i and up to two allowed reciprocal residue pairs, denoted by choices y_i=0,1 and an orientation sign x_i. Test whether a single t hits them all. Use one private odd coprime modulus greater than 2 for each overlap edge, as in the three-pair reduction. A vertex period is the product of its incident moduli; a representative for each y_i is specified on those moduli and assembled by CRT. We can thus specify the following edges directly:

- An always-active edge prescribes local representatives 1 at one end and eta at the other, for either choice, where eta is +1 or -1. It imposes x_i x_j=eta and no choice equality.
- An edge active at bit b prescribes 1 at both ends for y=b, and 0 at both ends for y=1-b. It always requires the neighboring bits to agree, and imposes x_i=x_j only when their bit is b.

The constraints follow simply by matching the signed residues on the edge modulus. For clarity, one may give each vertex an extra private factor greater than 4 with local residues 1 and 2 for its choices, each with their two signs. This makes all four states distinct, but creates no further compatibility constraints. Use the same pairwise-coprime construction for private factors as for edges.

## Copy a bit without copying its sign

Join the source and target with a fresh path of two edges, one active at bit 0 and one active at bit 1. Choice equality propagates along the entire path. But under either bit one edge is inactive, so no sign relation propagates from source to target. The internal vertex's sign can always be supplied. For parity of the graph one can use a path of length three instead: put opposite activations on its first two edges and either activation on the third. Again no sign path ever connects the endpoints. Use private internal vertices for every wire.

## A clause is an interruptible negative cycle

For a three-literal clause create a six-cycle, alternating three test edges and three always-active edges. Each test edge has its own endpoint pair; use two copy paths to set both of those endpoint bits equal to the Boolean variable of that literal. Set its test edge active exactly when the literal is false, allowing either polarity. Two of the three always-active edges impose equal signs and the remaining edge imposes opposite signs.

- If all three literals are false, the whole cycle is sign-active but its sign product is -1. No orientations work.
- If at least one literal is true, the sign-active part of the cycle is a forest. It has a sign assignment and no external sign coupling: the copy paths are interrupted, so every active segment off a clause attaches to at most one endpoint of its entire copy path. Internal path fragments have no other connections.

Use a shared hub bit for each variable, with separate copy paths to all its clause endpoints. The same bit reaches every occurrence; no active path ever ties clause orientations through the hub. Thus satisfiability of the signed clock instance is exactly 3-SAT. A bipartite overlap is possible: color each six-cycle alternately, give each hub the first color, and choose a length-two path to a clause endpoint of that color or length three to the other color.

All periods and representatives have polynomial bit size by the pairwise-coprime factorial construction. A global time of polynomial bit size certifies feasibility by checking its residue at each vertex, so the problem is in NP. The proof uses the standard 3-SAT decision problem, as stated in [Schaefer's introduction](https://www.khoury.northeastern.edu/home/lieber/courses/csg260/f06/materials/papers/max-sat/p216-schaefer.pdf).

The new mechanism is specific: one reciprocal pair allows only orientation constraints. A second pair allows a congruence to copy a choice even when it does not couple orientations. Alternating activations separate those two channels and encode the disjunction. Unlike the three-pair construction, this proof does not claim a parsimonious count of time residues.
