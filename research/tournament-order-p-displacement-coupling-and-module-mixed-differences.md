# Connected displacement coupling is necessary for prime Hamilton quotients

2026-12-26. Generalizes the [order-p integer monodromy formula](https://github.com/eliottcassidy2000/math/commit/34e64e25967a2d1898993c3570f3a566dd3cf881) and [direct pointed-state Hamilton quotient read](https://github.com/eliottcassidy2000/math/commit/6bbbfd0e9b276b5ad3a78f5d25cc86c31faa608f). Multi-module substitution has an exact mixed-difference law, but its independent symmetries prevent 7 times an unrelated prime.

## 1. Displacement coupling is an exact rank register

Let T admit an order-p automorphism pi for odd prime p, with q>=1 free p-orbits O_i and f fixed vertices. Label each free orbit by F_p with pi translating by 1. For distinct i,j let D_ij subset F_p be the displacement set of arcs from i to j. Define the coupling graph K on free-orbit names with edge ij iff 0<|D_ij|<p. This is well defined since D_ji=−(F_p setminus D_ij).

**Theorem.** In the group of independent translations on the q free orbits (fix all fixed vertices), the subgroup preserving the tournament consists exactly of tuples (t_1,...,t_q) in F_p^q satisfying t_i=t_j for every edge ij of K. It is isomorphic to F_p^c, c the number of connected components of K.

Indeed each internal arc structure is cyclic and arcs to fixed vertices are constant on a whole orbit. A cross arc set is preserved iff D_ij+(t_j−t_i)=D_ij. Nonempty proper D_ij cannot be invariant under a nonzero translation, since that translation generates F_p; empty or full D_ij imposes no constraint. Thus the independent translation rank is exactly c. Every automorphism acts freely on ordered Hamilton paths. Consequently p^c divides H(T), and if H(T)=pP for a distinct prime P then c=1. If further P>n, Aut(T)=C_p, since it also divides n!. This is a necessary connectivity constraint on displacement charts, not a claim that all connected charts produce prime quotients. The ten [one-fixed C7 examples](https://github.com/eliottcassidy2000/math/commit/6bbbfd0e9b276b5ad3a78f5d25cc86c31faa608f) and [two-fixed collision](https://github.com/eliottcassidy2000/each-problem/commit/7b6e5d88813cefaee7b7eb034328da23995e3b3c) have nonconstant cross displacement sets and pass the test.

The union of the free orbits of one coupling component need not be a tournament module: cross directions may vary between different named orbit pairs (each is full or empty). The independent simultaneous translation of the component is what is proved. This distinction avoids replacing the actual coupling graph by a quotient tournament without verifying uniformity.

## 2. Exact multi-module mixed differences

Let Q be a quotient tournament. Substitute at q named vertices independently chosen seven-site interval or Paley cyclic modules; between modules the arcs follow Q, and other quotient sites are singleton vertices. More general fixed context is allowed by treating all its physical sites as separately named. Let R_b(M) be the ordered cover count by b nonempty directed paths. Every full Hamilton path consists of contiguous runs in each substituted module, and a legal quotient word with b_i nonconsecutive occurrences of module i; therefore exactly

    H(T) = sum_b A_b product_i R_(b_i)(M_i),

where A_b counts the legal quotient words and is independent of the internal module charts. Conversely a legal word and the ordered nonempty path covers assemble a unique full path.

The normalized seven-site bank R_b/7 for b=1,...,7 is

    interval  25,234,954,2160,2880,2160,720
    Paley     27,234,954,2160,2880,2160,720.

The exact subset-cover recurrence in section 3 verifies it. Only b=1 changes. For any nonempty set S of changed quotient vertices, take the mixed forward difference Δ_S using the switch interval->Paley at each site. Then

    Δ_S H(T) = 14^|S| H(T/S),

where T/S contracts precisely those modules to singletons and retains all other charts unchanged. This is exact in every ambient context: each difference forces b_i=1, and contracting those single runs gives the quotient words for T/S. It generalizes the single-module gap 14H(Q).

Divide by 7^q to obtain P=H/7^q, an integer-valued Boolean polynomial of the chart switches. Then

    Δ_S P = 2^|S| H(T/S)/7^(q−|S|).

The remaining quotient is odd by Rédei and independent C7 divisibility, so every nonempty mixed difference has *exact* 2-adic valuation |S|. In particular modulo four the normalized ordinary count responds to the parity of the selected chart switches; higher bits retain contracted-context Hamilton counts. This is a normalized multivariate encoding theorem, but cannot produce H=7P for an unrelated prime P if q>=2: independent full substitutions have empty displacement coupling graph, forcing 7^q|H. The next construction must introduce a connected nonuniform coupling rather than another independent cyclic module.

Every R_b/7 for b>=2 is a multiple of 18. Thus when all remaining quotient sites are singletons,

    H(T)/7^q ≡ H(Q) product_i (25 if interval, 27 if Paley) (mod 18).

In particular a single Paley chart forces 9|H/7^q. This agrees with the earlier single-module obstruction.

## 3. Exact bank replay and scope

For internal M compute a(S), the number of Hamilton paths in each nonempty induced subset, by the ordinary endpoint recurrence. Start R_0(empty)=1, and recursively

    R_b(S) = sum_(empty != U subset S) a(U) R_(b−1)(S−U).

The first path chooses U and its order, so the covers are ordered with no empty member. Values on the whole seven-site set give the displayed table. An independent exact subset-convolution over all eight skew step sets verifies six interval charts and two Paley charts. No orbit-reduction assumption is needed to count the covers. The mixed-difference proof is all-order; the replay only verifies the seven-site local bank.

## Archive lenses

- [Marked Paley flag normalizer](https://github.com/eliottcassidy2000/each-problem/commit/546db87f940e6a9a284c981b18805e95360ea9a0): retaining diagonal translations is different from retaining independent translation coordinates; the coupling graph gives the exact dimension lost.
- [Higher module-cover comparisons](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/research/tournament-module-mod64-odd-cycle-parity-and-minimal-seven-witness.md) and [corrected Hall-hub grammar](https://github.com/eliottcassidy2000/math/commit/f89358d4c65b29fbb1f4864204cb6f94b2803abe): an absolute substitution transports the ordered-cover bank, not just scalar H.
- [Integer monodromy correction](https://github.com/eliottcassidy2000/math/commit/34e64e25967a2d1898993c3570f3a566dd3cf881) and [pointed-state quotient](https://github.com/eliottcassidy2000/math/commit/6bbbfd0e9b276b5ad3a78f5d25cc86c31faa608f) separate invariant counts and actual free orbit contributions.

No absolute Hamilton selector or infinitude of prime quotient counts is proved.
