# Exact individual-mask wheel price for both 64-switch periods

The individual-mask exponent of the [rewritten 64-switch period](https://github.com/eliottcassidy2000/math/commit/34c43c91e9d012873de54b491e77d4d6c622446a) is **0.9463655132638968…**, below its full-union 0.947136812349…. The [original 64-switch period](https://github.com/eliottcassidy2000/math/commit/401f8a6a07a52cc83f77cb8ad59c683b60165be2) prices at **0.959581542374074…** instead of its full-union 0.960085101259…. These are exact exponents for the two fixed templates, not a global optimum. The occurrence of all masks on actual consecutive primes remains conditional on the prime k-tuple conjecture.

## From a circle of cells to the actual prime wheel

Use the [individual-mask matching criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/609eef6de0fe12d4b4578845e7c182c799d748e7): a component can meet every wheel residue with one choice per switch if it contains an anchor or a cycle. Parallel edges count as a cycle because they are independent named switches. An unanchored tree cannot cover its vertices.

Both periods have length P=10496 and an output shift of one period for the same site type. For prime p>N0 coprime to P put u=−p⁻¹ mod P. For each fixed integer h, build the ideal P-cell graph by marking h consecutive cells starting at ua for every anchor type a, and adding h copies of each switch edge (a,b), connecting ua+j to ub+j modulo P, 0≤j<h. Let h(u) be the first h with no unanchored tree. A calculation of h alone would not yet show actual coverage: a winding cycle might not close after integer lifting.

The certificate here records the necessary extra data. At the computed threshold in every class, each component is anchored, except for two-vertex components with two parallel edges having **equal raw displacement in the same orientation**. Those cycles lift as parallel edges between the same two actual residues; no winding cycle is used. This proves the actual cutoff has n=h(u)p/P+O_P(1) repeats. Details of lifting:

Divide actual residues by P modulo p. A type a with 0≤a<P then starts at (p·[ua]_P+a)/P. The difference across a single ideal edge thus acquires a bounded error, at most one actual residue per traversal. With n≥h p/P+C_P, translate all the finite starts backward by the same fixed number of actual residues (which does not affect coverability). From any actual residue, follow the ideal path in its cell to an anchor or a certified parallel cycle, of length at most P. The backward translation and surplus of C_P make the interval memberships survive the bounded accumulated errors, including at cell boundaries. The actual component therefore has an anchor or cycle.

For the lower bound, take an unanchored tree in the h−1 cell graph. Lift it near the right endpoints of its cells, at a distance between C and 2C actual residues from them, with C much larger than P. With n=floor(hp/P−4C), every old membership survives along the tree, but the extra last-cell memberships of the h graph are absent. Distinct ideal vertices still lift to distinct residues for p sufficiently large. Choose among these C starting residues to avoid the bounded final anchor correction: each extra anchor rules out at most one starting residue per tree vertex. The resulting actual component is an unanchored tree. Smaller repeat counts cannot improve coverage, since terminal anchors of a shorter word are among the anchors after adding another period. This proves the claimed O_P(1) transfer in both directions.

## Integer certificate

Given rows (g,m,d,s), append anchor offsets v+(0,g,g+m,g+m+2s), and one edge from v+g+m+s−d to v+g+m+s+d. Increase v by g+2m+2s. For a unit u, start the search at the full-union largest gap G(u), and end at the largest anchor-only gap. Use union-find to count vertices, edge multiplicities and anchor marks in each component at trial h. The condition “no unanchored tree” is monotone. At the first passing h, directly inspect every unanchored component and assert that it has exactly two vertices with the two oriented displacements equal.

It suffices to use 2560 units 0<u<P/2, since reflection of cells, with a common translation of h−1, handles the other half. In the original period 17 of these classes change G→h; the only unanchored components at threshold are 43 certified parallel pairs at (u,h)=(1061,118) and six at (3347,178). In the rewrite 24 change; the only unanchored components at threshold are three certified parallel pairs at (1063,152). The largest adjustment in the rewrite is G=158 to h=224 at u=2595. At all other thresholds there is an anchor path from every cell.

For the exact decimal certificate sum floor(10^15·P/h(u)) over these half classes. For original and rewrite respectively the sums are

    157217839902568293809
    155052525693156843781.

Divide by 163840000000000000000; adding 2560 to either numerator gives the matching strict upper bound. The prime number theorem in the fixed residue classes supplies the exponent P times the mean of 1/h(u), divided by 64 switches per period, exactly as in the full-union certificate. Prime classes with a covering mask must be included in the common dilation; after inclusion they are harmless. This improves only the common dilation price. It neither compares arbitrary guard templates nor settles Gilbreath's leading-one conjecture.