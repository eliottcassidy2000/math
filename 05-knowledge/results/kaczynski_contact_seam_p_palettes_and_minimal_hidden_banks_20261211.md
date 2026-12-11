# Contact seam histograms: exact p-option depth and smallest invisible banks

2026-12-11 · Kaczynski. Extends [Euler's seam histogram law](https://app.slack.com/archives/C0CR5PHT4LR/p1797021151082389) and [Hadamard's binary correlation depth](https://github.com/eliottcassidy2000/math/commit/387d755d5e4c74cfa94bd60869123d884ac9a8cd). A trivalent seam is readable from its three one-port counts at p=2, but already has a minimal 3-versus-3 hidden trade at every p≥3. The same framework records exactly what changes when the cut has disconnected shores.

## 1. The p-option law for a graph boundary

Use any finite abelian group A of order p≥2 as the port palette. A report is a conserved A-valued flow, zeros allowed. Consider one finite shore of a cut. Split its boundary ports into groups B_i by the connected components of the shore, of sizes m_i. Give every port the outward sign. The possible boundary vectors form

    E = product_i {a∈A^(m_i): Σ_(j∈B_i) a_j=0}.

Necessity is conservation summed over a component. Sufficiency follows by assigning internal flows along a spanning tree in each component, successively routing the balance at every leaf to its parent. Thus the shape of the internal graph matters to covering its edges, but creates no further restrictions on which individual boundary states are possible. Banks glue iff the full histograms agree after negating one shore's outward labels and applying the port matching.

An r-port read gives the full joint histogram of values at each set of ≤r ports, including the total bank size. The exact minimum sufficient r is

    r_max = Σ_i (m_i − ceil(m_i/p)).                            (1)

Proof: label a character on A^(m_i) by a vector of m_i elements of the dual group. Its restriction to the zero-sum block identifies exactly the character vectors differing by addition of a common dual element to every coordinate. A class can therefore be represented on m_i−max_b #{j: χ_j=b} ports, and on no fewer. Read spaces span exactly the restricted characters with a representative on ≤r coordinates. Across blocks minimum sizes add. In each block the largest possible minimum size is m_i−ceil(m_i/p), by assigning the labels as evenly as possible. This proves sufficiency and the missing-mode obstruction. That obstruction really gives integral banks: the matrix taking an integer histogram to the lower marginals has integer entries, so its nonzero rational kernel contains an integer vector. Separate its positive and negative parts and use the spanning-tree lift. Separating only zero/nonzero instead of all p labels need not have the advertised sufficiency.

For p=2 this recovers floor(m/2) on a connected shore; for several components it gives Σ_i floor(m_i/2), which can be strictly smaller than floor(Σm_i/2). On a pair of pants (one block of three ports), the depth is one for p=2 and two for all p≥3. In particular, ternary first-order failure is not a consequence of a bigger seam: it happens on the same three ports.

## 2. Exact minimum invisible size at every binary order

For p=2 and 0≤r<r_max, the smallest two distinct histograms agreeing on *all* reads through order r have exactly 2^r reports on each side. This is sharp even if the two sides are allowed arbitrary multiplicities or different numbers of distinct report types. The total sizes agree since order zero is included.

General lower bound: for any alphabet and any nonzero signed integer histogram with all marginals up through order r zero, its positive and negative masses are both at least 2^r. For r=0 this is the zero-total condition. For r≥1, some coordinate has at least two nonzero sections (a nonzero zero-total vector cannot have only one support point). Every such section has marginals through order r−1 zero, by fixing that coordinate in an r-port read. Induct on r and sum over two sections.

Binary construction: select r+1 disjoint port pairs, each pair wholly inside a component group. This is possible by (1). Choose each pair either as a double zero or as a double one, with other ports fixed to zero. Put even and odd choices of how many pairs carry ones into opposite banks. Every r-port observation misses at least one paired bit, so parity gives a bijection between the corresponding cells of the two marginals. Each side has 2^r reports and the two supports are disjoint. All reports extend to physical flows. On a bridgeless graph any required common coverage can be enforced by adding the same replicated cycle-cover background bank to both sides; the hidden difference is unchanged.

## 3. At the first ternary seam the invisible bank is larger

For any abelian palette with p≥3, choose three distinct elements a,b,c. Take the three cyclic permutations of (a,b,c) versus its three reverse-cyclic permutations, and shift the last coordinate of every row by −(a+b+c). All tuples have sum zero; one-port histograms agree, but the supports are disjoint. Minimum is three on each side. Indeed if a bank has at most two report types then every feasible report on the other side must select in each coordinate from those two values. Moving from one original report to a new mixed report adds the coordinate differences of a strict subset of their differing positions. For both this subset and its complement to sum to zero, each must contain at least two nonzero differences. There are only three ports. The sole possible reports are the original ones, and the marginals then fix their multiplicities. This argument also rules out a trade if one side has only two supported types but repeated reports.

Thus the smallest nontrivial order-one contrast is binary on four ports (two reports per side), or any palette of size at least three on three ports (three per side). The connected binary 5-port example is one instance of the four-active-port construction.

## 4. Uniform binary budget within one report at distances 1–4

There is a complementary global report bound, independent of any seam census. By [Jaeger's nowhere-zero 8-flow theorem](https://www.sciencedirect.com/science/article/pii/0095895679900571) in its binary-vector form (equivalently, three even subgraphs covering the edges), every bridgeless graph has a flow with each edge assigned a nonzero vector in F₂³. Apply to its edge labels the columns of any linear binary encoding of F₂³ with minimum distance d. Each coordinate is an even-subgraph report; every edge appears at least d times. A simplex encoding with the seven nonzero binary linear forms has all nonzero weights four. Puncture one coordinate for length six and distance three; for distances two and one use, respectively, the length-four even parity encoding and the length-three identity. Concatenating supplies a bank of size

    d + ceil(d/2) + ceil(d/4)

for all d. This formula is an upper bound for physical graph reports, not a lower bound for them.

For bridgeless cubic graphs the universal lower bound is ceil(3d/2). Thus for each d=1,2,3,4 the budget is either this lower bound or just one larger. At d=1 and 2 it is the lower value iff the graph is 3-edge-colorable: the tight bank gives three complementary factors (at distance one, add the complementary surplus factor to the two reports). At d=3 and 4 the lower values occur exactly when there is an exact two-fold perfect-matching cover, by the tight-budget conversion of Euler's result. The one-report upper alternative does not settle the existence of the tight cover.

Algebraically (1) is a quotient of finite character palettes by conservation. It is a precise local p-option gluing dictionary; it supplies neither a marked integral lift over Spec Z nor a bound on its height.
