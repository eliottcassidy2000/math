# Metagraph laws: score height, strong components, and the odd mirror

We count a line once, but count two incidences for a loop. A tiling fixes the directed spine 0→1→…→n−1. Its m=binom(n−1,2) free chord bits form the port space. Reflection τ reverses the frame and takes the converse. The involution φ flips every free chord. A line is {t,φt}; it is blue if τ fixes its ports and black otherwise. Merge tournament classes with their converses, not with their φ partners. Write Ω=floor((n−1)²/4).

## 1. A forced core and an exact boundary census

The SCCs occur consecutively in every directed spanning path; each inter-SCC comparison points forward. A nonstrong tiling therefore has 0→n−1. Call that port *open*, and call a port *closed* when n−1→0 supplies a Hamilton cycle. Flip partners differ on that very chord. Orient each line open→closed. In particular:

- Nonstrong nodes form an independent set, with no loops, in either color and with or without merging. Strong nodes form a vertex cover.
- The closed port count of an unmerged class is n times its number of directed Hamilton cycles, divided by |Aut(T)|. A directed cycle here is counted modulo cyclic rotation, not reversal. This follows by marking a starting position and dividing by the free automorphism action on the resulting ordered paths.
- Thus the edge-count identity is exact: the strong–strong count is the total line count minus the total number of nonstrong ports, in each color separately. There is no incidence factor of two in that subtraction.

Let T(x)=1+Σ_{n≥1}2^m x^n and A(x)=Σ_{n≥1}a_n x^n count all and strong labeled-spine tilings respectively, using m=0 for n=1. Unique SCC factorization says T=1/(1−A). Let B(x)=1+Σ_{n≥1}2^Ω x^n. A symmetric tiling is a palindrome of strong blocks, with converse-reflection in each pair and a possible symmetric strong central block. The series of nonempty strong blue ports is exactly (1−A(x²))B(x)−1. Thus both strong–strong edge count sequences follow from scalar series, even though the individual adjacencies do not. Similarly, for unmerged isomorphism classes replace T by the ordinary class series and B by the self-converse class series. The same language of words and palindromes computes the corresponding strong classes.

## 2. Every line has a forced score displacement

Let d_i be the score at the open port, meaning outdegree. Under φ the interior scores go to n−1−d_i, and the first and last scores go to n−d_0 and n−2−d_{n−1}. Since the directed triangle count is C₃=binom(n,3)−Σ_i binom(d_i,2), it changes by exactly Δ=C₃(closed)−C₃(open)=d_0−d_{n−1}−1. In a blue port d_{n−1}=n−1−d_0, so Δ=2d_0−n.

**Consequences:** Every odd-order blue graph is bipartite by triangle parity. In particular it has no blue loops, at any odd order. For even n any blue loop requires d_0=n/2. Equal triangle count is not sufficient: at order eight there are 640 blue lines with zero triangle displacement, but only four loops. Neither the score ladder nor color degrees tell us which pairs actually coincide.

The full directed displacement generating polynomial of the open ports, one per line, is

    all:   2^(m−1) z ((2+z+z^(−1))/4)^(n−3)
    blue:  2^(Ω−1) z^(4−n) ((1+z²)/2)^(n−3)
    black: all − blue.

Indeed after fixing the long chord, the remaining free chords at the two ends are independent in the full cube. On the blue slice each remaining first-end bit is paired to the corresponding last-end bit, with n−3 independent pairs. Both means are one, but variances are (n−3)/2 and n−3 for all and blue. This makes the triangle count a size-dependent arrangement test, not just a loop exclusion: the exact line inventory by height displacement is fixed in advance.

## 3. The odd mirror is a reversal of the whole blue graph

Let n=2k+1. On a self-converse class choose an involutory anti-automorphism α. Reverse just the k mate comparisons {v,αv}, not any others. The resulting class D(T) is well defined: all involutory anti-automorphisms are conjugate by Aut(T). In fact |Aut(T)| is odd, since an involution in the automorphism group would swap some directed pair. The extended group of automorphisms and anti-automorphisms has twice that odd order, so its order-two Sylow subgroups are conjugate; conjugation by an anti-automorphism can be replaced by conjugation by an automorphism by composing with the given involution.

An α-symmetric spanning path passes through the fixed central vertex and uses none of the k mate comparisons. So it survives intact; precisely its closing chord is reversed. On symmetric spine presentations this is the same coordinate XOR at every port, on positions (i,n−1−i). That XOR commutes with φ and conjugates the open→closed orientation to its reverse. Consequently:

1. D is an involution of the blue multigraph, swaps open-only and closed-only classes, and exchanges the two endpoint counts class by class while preserving the blue degree.
2. It fixes no class: each self-converse class has odd total port degree by [Rédei](https://arxiv.org/abs/2307.05569) and odd |Aut|, and odd blue degree because the remaining ports pair under τ.
3. Flipping a mate arc v→αv changes C₃ by d_v−d_{αv}−1, which is odd because d_v+d_{αv}=n−1 is even. The k arcs are disjoint. Thus D preserves triangle parity at n≡1 mod 4, and exchanges it at n≡3 mod 4.
4. There is no blue class edge to its own dual when n≡1 mod 4. When n≡3 mod 4 and n≥7 the multiplicity between a class and its dual is even: the XOR permutes those lines without fixing any line as a pair of presentations, since it is neither the zero mask nor the full φ mask. Hence those adjacencies disappear in the odd-multiplicity support. At order seven there are exactly two such dual pairs, each with two lines.

This identifies a second symmetry of the arrangements, distinct from the converse merge. In particular the equality of open-only and closed-only class counts is forced, not a fit to 2,9,91.

## 4. Even order: the closed ports come in twos

On closed presentations shift the starting point one step around the directed Hamilton cycle, reindexing the spine. Rotation ρ has period n, and τρτ=ρ^(-1). Each rotation orbit has length l dividing n with n/l odd: returning after l identifies a rotation of the actual cycle by an automorphism of order n/l. If n is even, l is even. On a τ-invariant rotor, τ(t)=ρ^s t. In even order s must be even: an odd shift composed with the path reflection fixes two original vertices, which no anti-automorphism can do. The congruence 2j≡s (mod l) therefore gives exactly two symmetric closed ports on that rotor; a rotor paired with another gives none. In odd order the same congruence instead gives exactly one on each τ-invariant rotor. In even order every blue node has an odd number of open ports and an even number of closed ones. In particular a strong pure-blue node is impossible when 4 divides n: its nonempty Hamilton-cycle rotors would have even length divisible by four but at most two ports fixed by τ. Existence of a Hamilton cycle in a strong tournament is [Camion's theorem](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v32i4p58/pdf).

## 5. The black lift has a sign, not just a count

For n≥3 reflection τ fixes at least the long-chord position, so τ cannot send any t to φt. Each black line is paired with a distinct reflected line, which explains the even multiplicity at **every merged endpoint pair**, loops included. Over two paired classes split each merged node into a + and − sheet. A reflected line pair between such nodes carries a bit: equal sheets or opposing sheets. Changing the sheet name at one end toggles its incident bits. On the paired-only induced subgraph, the xor along a closed walk is unaffected; a connected piece lifts to two components exactly when every closed walk has xor zero. This follows by lifting paths from one root; opposite-sign parallel edges already make a nonzero walk of length two. Black lines to a self-converse class instead attach once to each sheet, so the split is only a signed two-cover away from those nodes. Counts alone cannot supply the lift data.

## 6. Exact census and remaining separation

| n | labeled tilings | classes | merged | blue lines | black lines | blue loops | black loops | both colors on pair | strong–strong blue | strong–strong black |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 2 | 2 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| 4 | 8 | 4 | 3 | 2 | 2 | 1 | 0 | 0 | 1 | 0 |
| 5 | 64 | 12 | 10 | 8 | 24 | 0 | 4 | 0 | 6 | 12 |
| 6 | 1024 | 56 | 34 | 32 | 480 | 2 | 24 | 4 | 27 | 364 |
| 7 | 32768 | 456 | 272 | 256 | 16128 | 0 | 114 | 50 | 239 | 14150 |
| 8 | 2097152 | 6880 | 3528 | 2048 | 1046528 | 4 | 618 | 158 | 1978 | 981950 |

| n | blue ports | self-converse classes | strong self-converse classes | blue loops | open-only | closed-only | max pair multiplicity | odd-edge support component sizes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 2 | 2 | 1 | 0 | 1 | 1 | 1 | 2 |
| 4 | 4 | 2 | 1 | 1 | 1 | 0 | 1 | 2 |
| 5 | 16 | 8 | 6 | 0 | 2 | 2 | 1 | 8 |
| 6 | 64 | 12 | 9 | 2 | 3 | 0 | 2 | 12 |
| 7 | 512 | 88 | 79 | 0 | 9 | 9 | 2 | 88 |
| 8 | 4096 | 176 | 162 | 4 | 14 | 0 | 4 | 176 |
| 9 | 65536 | 2752 | 2661 | 0 | 91 | 91 | 3 | 2752 |
| 10 | 1048576 | 8784 | 8599 | 24 | 185 | 0 | 6 | 8784 |

The full census uses every spine board through order eight, grouping by re-reading each tournament along all directed Hamilton paths. The blue-only census goes through ten: two symmetric boards are isomorphic exactly when their α-marked readings are related by a relabeling commuting with α, by the odd-group conjugacy argument above. Only the first half of a mirrored path has to be searched. Both censuses agree on the overlap. Each full merged support through eight is connected; each blue odd-edge support through ten is connected. These are measurements, not all-order connectivity theorems. The exact cut, rotor, score-transfer, and duality laws above are all-order; they rule out plenty of wrong arrangements even among graphs with the prescribed node and degree counts.

**Next sharp targets.** Determine whether every strong self-converse class admits a closed blue port (true in this census), and whether the odd-multiplicity blue support is always connected. The former is an equivariant cycle-extension problem, not an ordinary Hamilton cycle theorem; the latter must survive deletion of every even-multiplicity class adjacency. The replay prints labeled representative masks, multiplicity histograms, types, and support components via its returned arrays.

### Order ten breaks the early blue-self extrapolation

The 24 blue loops occur on **24 distinct classes**, each carrying exactly one blue loop. Thus the early small-order guess of 2^(n/2−2) blue-loop classes, fitting 1, 2, 4 at orders 4, 6, 8, would give eight at order ten and is false. To reproduce the extra count, increment a separate loop-node counter in the `a===b` branch of `blueOnly`, once for each distinct class pair key rather than once per edge. Both counts return 24.

The [folded controller tournament](FOLDED.md) gives the local mechanism behind the same blue moves: keep the half-spine comparisons, reverse the controller arrows exactly on its pair links, and update their polarity.
