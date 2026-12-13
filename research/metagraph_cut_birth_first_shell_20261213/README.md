# The first topology shell of the blue/black tournament metagraph

**Theorem.** On a marked Hamilton path, the two complementary tilings' reachability topologies at the first backward-edge scale recover the **whole** shortest-backward-pin word, up to global complement if the line is undirected. Blue lines have an even number of cuts that collapse at this scale at both endpoints. The exact all-order distributions are given below. The entire multiscale topology pair is not a complete invariant: for every n≥5 one pair of profiles hides at least `2^(binom(n−1,2)−n)` lines.

The convention is the repository's [literal line definition](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/05-knowledge/hypotheses/HYP-3808-merged-metagraph-blue-black-line-parity-structure.md): fix the Hamilton path, flip every non-path pin for the other endpoint; blue means fixed under anti-diagonal reflection. The topological data here are on **lines with their marked path charts**, not intrinsic full barcodes on an unmarked metagraph node. Different tilings of an isomorphism class may have different path charts.

## A literal chain in the lattice of topologies

Label the Hamilton path 1→2→⋯→n. At scale zero retain no arcs. From scale one retain the path, and at integer scale s≥2 also retain every backward arc k→i of span k−i≤s. Upper sets for directed reachability are a finite Alexandrov topology. Increasing s only adds reachability, so its topologies form a decreasing chain by inclusion: discrete at zero, the usual chain topology of the marked order (n+1 open sets) at one, and progressively coarser topologies afterward. At full scale reachability is that of the original tournament: discarded forward arcs are already supplied by the path. The strong case has indiscrete topology. This is a topology of the directed order, not the usual Euclidean topology.

Put a cut between each consecutive pair of path vertices. A cut survives exactly when no retained backward arc crosses it. One backward arc opposing the forward path makes its entire interval mutually reachable. Intervals overlap at vertices exactly as their cut intervals connect, so the surviving cuts determine the strong components as consecutive blocks. The only opens are the suffix unions of those blocks, together with the empty set. Thus the filtration on each chart is encoded by the first crossing span of each cut, or infinity when no backward edge crosses it.

For every cut and each complement pair, at least one side collapses it already at span two, since that cut has a crossing span-two pin and the pin flips. No cut ever survives on both sides after scale two. At full scale the two sides cannot both be nonstrong: the pin from last to first, when backward, collapses every cut. This recovers the [previous closed/open separation](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/05-knowledge/results/metagraph_20261020_closed_open_tilings_pure_blue_alphabet.md) but also records the onset at each cut.

## First-shell inverse and the color polynomial

Write u_i for the backward bit on (i,i+2), for 1≤i≤ell=n−2. At an internal cut j the span-two coverage at the two line endpoints is governed by the two bits u_(j−1),u_j and their complements. If they agree, just one endpoint collapses the cut. If they disagree, both endpoints do. At the first cut the ordered endpoint that collapses it reads u_1. Thus the ordered pair of topologies reads u_1 and every successive transition. It reconstructs u exactly. Forgetting the endpoint order forgets only which of u and 1−u was named first.

Let J denote the number of cuts both sides collapse at span two. It is the transition count of u; in particular the sum of the numbers of surviving cuts at the two endpoints is n−1−J. Equivalently their numbers of open sets sum to 2n+2−(n−1+J)=n+3−J, using opens=surviving cuts+2 at each endpoint.

Set m=binom(n−1,2), h=ceil(ell/2) and Omega=floor((n−1)^2/4), the number of reflection orbits of all pins. For undirected lines, the exact polynomials whose z^j coefficient counts J=j are
`all:  2^(m−ell) (1+z)^(ell−1)`,
`blue: 2^(Omega−h) (1+z²)^(h−1)`,
with black obtained by subtraction. For the first formula choose the initial bit and transitions, freely fill the other pins, and divide by two for complement pairing. For blue, u is palindromic, so transitions occur in mirrored pairs and the first h bits specify the word; the other reflection orbits are free. This proves, for example, that an odd J certifies a black line, but an even J need not imply blue. The count is over the original line-multigraph, keeping parallel edges or self-lines with their own charts.

## A large exact blind fiber

For n≥5 choose one of the two alternating u words. All internal cuts now collapse at span two at both endpoints. At each end choose its unique crossing span-three pin to have the opposite bit from the local span-two pin. These two span-three pins are distinct. Both end cuts have then collapsed on both endpoints by span three. Both graphs are indiscrete thereafter regardless of any other arc.

Exactly n pins were prescribed, so 2^(m−n) completions share these complete topology profiles. No two completions in this set are complement-paired with each other since u is fixed, so they represent distinct lines. At even n every such line is black because the alternating word has even length and is not palindromic. In odd n the short prescriptions are reflection-compatible and many long pins still do not enter the topology. Hence the topological ladder reads a real first-shell coordinate and has an exponentially large blind fiber in the remaining comparisons.

[Replay](replay.js) exhausts tilings through n=7, checks both generating polynomials and the topology inverse, and verifies the blind construction by actual cut lifetimes.
