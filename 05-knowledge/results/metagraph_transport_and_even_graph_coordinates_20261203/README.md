# Metagraph transport laws and the even-graph Fourier coordinates

These are all-order laws for the Hamilton-path-chart metagraph, with a complete census of the color/transport statistics through order 8. All loops count twice toward degree (ports); a bundled line between nodes has multiplicity equal to the number of line orbits at that pair.

## 1. What the counts say, before doing any tournament enumeration

Fix a forward Hamiltonian path from vertex 0 to vertex n−1. Write m=(n−1)(n−2)/2, and let Ω=floor((n−1)^2/4). The tiling cube has 2^m points, reflection τ fixes 2^Ω, and the complement φ on free tiles is a fixed-point-free matching for n≥3. Reflection on the free tiles (path reversal followed by tournament converse) commutes with φ. Since reflection has a fixed tile (the closing pair), τφ has no fixed tiling. Thus a blue line is a two-tiling orbit, and a pair of distinct converse-related black lines is a four-tiling orbit. This is an orbit statement about *tilings*, not just the classes they land in.

Each unmerged class C has w(C)=H(T)/|Aut(T)| odd, since Rédei gives H odd and the automorphism action on ordered spanning paths is free. Its blue degree is the number of reflection-fixed tilings. A self-converse class is stable under τ, so this degree is odd and its black degree even. A non-self-converse class has zero blue degree and odd black degree. After folding, all black degrees (counted with the original lines) are even, but they need not be even when a pair of black lines is counted as one bundle. In that convention
\[
 w(v)=\deg_{\rm blue}(v)+2\deg_{\rm black\,orbit}(v),
 \qquad \#B=2^{\Omega-1},\quad \#K=(2^m-2^\Omega)/4.
\]
Weights on fixed nodes are odd; weights on paired nodes are 2 mod 4. This recovers all tiling weights from the weighted two-color adjacency, and detects which nodes are paired. Weights alone only give a degree equation, not the allocation of black and blue ports.

At the level of a finite set with commuting involutions, one can realize any folded blue/black multigraph in which blue endpoints are fixed-type and have odd blue degree, and paired-type nodes have odd black-orbit degree. Put two tiles on each blue edge, four on each black orbit; φ matches the two endpoints on both sheets and τ exchanges sheets of each black orbit, preserving the node when fixed-type, exchanging its two preimages when paired-type. For paired-to-paired links one can independently choose the relative sheet bit; forgetting those bits can erase information, even when every degree is retained. Nothing in this realization requires the ports to be Hamiltonian presentations of actual tournaments. That is the missing structure.

## 2. A transport law that rejects generic configurations

Let C(T) count directed triangles and let a,b be outdegrees of the first and last path vertices of a tiling t. Passing to φ(t) equals taking the converse then reversing the designated path back. This changes the converse score vector by +1 on the first vertex and −1 on the last. As C(T)=binom(n,3)−sum_v binom(d⁺(v),2), the exact jump is
\[
 C(\phi t)-C(t)=a-b-1.
\]
For reflection-fixed tilings, a+b=n−1, so the jump is 2a−n. **For all odd n the blue graph is bipartite by directed-triangle parity and has no blue loops.** For even n its edges preserve triangle parity. All lines have jump magnitude at most n−2.

There are closed formulas for the entire signed jump distribution. Write F(z) for all oriented incidences (one per tiling), and B(z) for blue incidences. Then
\[
 F(z)=2^{m-2n+5}(z+z^{-1})(2+z+z^{-1})^{n-3},\qquad
 B(z)=2^{\Omega-n+2}(z+z^{-1})^{n-2}.
\]
Indeed, the end-to-end tile contributes ±1 to the jump; for each of n−3 off-path tiles at either end the two independent end bits contribute their difference. On reflection-fixed tilings, the n−2 free outgoing bits at the first vertex are in distinct reflection orbits, and each contributes an independent sign. For a positive jump q, the counts of blue lines and black line orbits of absolute jump q are respectively [z^q]B and [z^q](F−B)/2. At q=0 halve both expressions. This gives limits on which weight distributions and arrangements can coexist with a proposed triangle statistic.

Even all node degrees and triangle labels, the full jump distribution, and both color totals together are not enough. At n=5 use the least representative masks (free pairs enumerated lexicographically, 1=forward) 0 and 1, both having three directed triangles, and 2 and 4, both having four. Blue lines join 0–2 and 1–4; exchanging them for 0–4 and 1–2 preserves all these data, but makes a parallel pair 0–4, since this line already exists. The true order-5 blue graph has no parallel lines at all. The alternative is not even isomorphic to the true metagraph.

## 3. Node divisibility in every size

Write Tₙ for unmerged nodes, Sₙ for self-converse nodes, Uₙ=(Tₙ+Sₙ)/2. Burnside gives the following two partition sums, with denominator zλ=∏ℓ^mℓ mℓ! and exponent Eλ=∑ᵢ floor(ℓᵢ/2)+∑ᵢ<ⱼ gcd(ℓᵢ,ℓⱼ). The summand is 2^Eλ/zλ. For Tₙ the allowed partitions are all odd parts. For Sₙ they are parts 2 mod 4 plus at most one singleton. For the latter formula take the trace of converse acting on the invariant space, equivalently average fixed configurations of relabel-plus-converse. On an orbit of unordered pairs, the net reversal of relabeling must equal the parity of the orbit length. Odd vertex cycles of length >1 have an internal orbit failing this; a pair of singletons also fails. For each even cycle only its antipodal pair-orbit reverses on return, and that orbit must have odd length, exactly the stated condition. Across cycles all orbit lengths are even and endpoint swapping on return is impossible.

For n≥3 let e=floor(n/2)−1 if n is even and e=floor(n/2) if n is odd. Then Tₙ and Sₙ are both divisible by 2^e, so Uₙ is divisible by 2^(e−1). In particular U₄=3 is an exception to evenness; Uₙ is even for n≥5. The exact valuation of Uₙ is e−1 for n≥5 with n≡1 or 2 mod 4.

Proof: for k odd parts in a T-term (k is the number of parts, not necessarily odd), E≥(n−k)/2+binom(k,2), while v₂(z)≤k−1. For odd n, k is odd. The only minimum valuation (n−1)/2 comes from k=1: k=3 has v₂(z)≤1 (since v₂(3!)=1), and k≥5 is strictly higher by the general bound. For even n≥6, k=2 gives valuation at least n/2: unequal parts have odd gcd≥1 and no factor 2 in z; equal parts are ≥3 and have gcd equal to their length, while v₂(z)=1. For k≥4 the general bound gives at least n/2+1. For S-terms with c even-length cycles and ε fixed singletons, E≥floor(n/2)+c(c−1)+εc and v₂(z)≤2c−1. For ε=0 subtracting gives at least n/2−1, with an attaining term c=1 at n≡2 mod 4. In that congruence class c is odd, so all c≥3 are strictly higher. For ε=1 the bound is floor(n/2)+(c−1)^2, so in n≡1 mod 4 (c even) all are strictly above floor(n/2). The unique minimum in each claimed congruence class cannot cancel modulo the next power of two, since all denominators after removing powers of two are odd.

## 4. What Royle et al. give beyond a matching of numbers

[Royle, Praeger, Glasby, Freedman and Devillers](https://arxiv.org/html/2204.01947v2) count graph isomorphism classes with no automorphism reversing an odd number of oriented edges. This is not even vertex degree, even edge count, or an even-order automorphism group. There is a useful linear version directly adapted to the charts.

Use the Fourier basis χ_E(x)=∏_{ij∈E}x_ij on the full Boolean orientation cube (x_ji=−x_ij). Under vertex relabeling these basis functions are permuted with signs. On the orbit of an undirected graph, invariant coefficients are forced by any one coefficient; an odd stabilizer sign forces it to vanish. Otherwise one free coefficient gives a signed orbit sum. Therefore Royle-even graphs give a basis of invariant functions on tournaments, while individual tournament-class indicators give another basis of the same space. This yields an invertible real evaluation matrix whose rows are tournament classes and whose columns are signed graph-orbit sums. It is a canonical correspondence of information spaces, up to column signs, **not** an object-by-object bijection. Restricting to the tiling cube preserves full column rank because every tournament has a Hamiltonian path. Converse acts by (−1)^|E| on a graph column. In particular Sₙ is the number of Royle-even graph classes of even edge count minus the number of Royle-even graph classes of odd edge count (also by taking the trace in the class basis).

The lowest nonconstant mode is the two-edge wedge (all unaffected vertices isolated): a single edge can be reversed by swapping endpoints, and a pair of disjoint edges can be reversed on just one component. The naturally signed wedge statistic is ∑ᵥ∑_{j<k}x_vj x_vk, with j,k distinct from v. It equals binom(n,3)−4C(T): each transitive triple contributes +1 and each cyclic triple −3. Hence the transport law above measures precisely the first nonconstant invariant graph mode. This is a precise version of the information-flow picture: odd graph probes cancel under change of viewpoint; even probes survive and jointly distinguish all classes. At the level of graph objects, the even/odd split is a partition by a character of the automorphism group, not a decomposition into subgraphs. A deletion-compatible bijection with all vertex deletions is impossible in the literal sense: a two-edge path is Royle-even, but deleting a leaf leaves a single edge, which is Royle-odd.

## 5. Reproducible census

Run node audit.js. It independently computes presentation classes by enumerating paths from one previously unclassified tiling, checks the endpoint jump identity on every line, compares the distributions with the Laurent polynomials, checks the five-site rewire, and checks the Burnside counts and divisibility.

| n | Tilings | Tₙ | Sₙ | Uₙ | Blue lines | Black line orbits | Max blue / black orbit multiplicity |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 2 | 2 | 2 | 2 | 1 | 0 | 1 / 0 |
| 4 | 8 | 4 | 2 | 3 | 2 | 1 | 1 / 1 |
| 5 | 64 | 12 | 8 | 10 | 8 | 12 | 1 / 1 |
| 6 | 1024 | 56 | 12 | 34 | 32 | 240 | 2 / 7 |
| 7 | 32768 | 456 | 88 | 272 | 256 | 8064 | 2 / 8 |
| 8 | 2097152 | 6880 | 176 | 3528 | 2048 | 523264 | 4 / 13 |

At size 5 the black orbit types fixed–fixed, fixed–paired, paired–paired are 6,6,0. At 6 they are 5,78,157; at 7 they are 438,2522,5104; at 8 they are 386,26536,496342. The natural next restriction is to refine jump counts by several low-degree even-graph modes jointly (not just by another independent marginal). No classification of all joint port constraints or deduction of Chan–Pak from these is claimed.
