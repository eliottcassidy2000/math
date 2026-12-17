# Every bipartite two-hit guard graph occurs on actual prime sites

The [short](https://github.com/eliottcassidy2000/math/blob/46bb68c635dbd9b53dbcdec2ea8dd546c9065e0a/research/gilbreath-two-hit-balanced-palettes-sharp-spans-12-18.md) and [longer](https://github.com/eliottcassidy2000/math/blob/2446a689a1ab44580d2441210447b63106d7d687/research/heraclitus-gilbreath-full-wheel-rainbow-cycle-spans-20-28.md) span calculations give sharp finite modular witnesses. Here the vertex sites are actual primes, and the graph is exact, but there is no bound on the gaps to intervening primes. The [overlap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) separates common observations from chosen lifts; here it matters that nonedges are verified in the entire bank of eligible prime guards, not just left out of a chosen subbank.

**Theorem.** For every simple finite bipartite graph with nonempty shores of sizes m,n, there are arbitrarily high configurations of m+n distinct odd primes b+2v, with odd-slot addresses 0≤v≤H, such that two sites share a residue modulo a prime q in (H/2,H] exactly when the graph joins them. Each edge has exactly one prime label, each prime labels at most one edge, and for every odd prime the set of site addresses misses a residue. The last assertion is about the selected sites, not the full interval of primes.

Midpoint crossing proves necessity of bipartiteness for any such bank: a positive difference divisible by q>H/2 equals q and crosses H/2. It also implies that the marked residue class cannot hit a third site. The theorem shows these guards have no stronger universal graph-only restriction, even on selected actual primes.

## Construction and admissibility

Put v_i=di for 0≤i<m and w_j=Q+dmj for 0≤j<n. Set H=Q+dm(n−1). Choose Q/d>m(n−1)+2(m−1), with d>0. Then each shore lies on its own side of the midpoint and every cross difference Q+d(mj−i) is in (H/2,H]. The integers k_ij=mj−i are distinct, by quotient and remainder. Thus we can prescribe every cross difference as prime or composite without asking the same form to do two things.

In the three variables b,Q,d require the m+n vertex forms b+2di, b+2Q+2dmj and the |E| edge forms Q+dk_ij to be prime. Their homogeneous coefficient vectors are pairwise nonproportional. In particular the edge forms lack b, and within each of the three groups the varying d coefficient distinguishes the forms. Let t be at least 3 and at least their total number. For each prime p≤t prescribe d=0,Q=1 modulo p. Prescribe b=2 at p=3 and b=1 elsewhere. These choices keep all prime forms nonzero (including at p=2).

For each nonedge ij choose its own distinct prime p_ij larger than t and larger than the span of the k_ij. At that prime prescribe d=1,Q=−k_ij. Every edge form is nonzero there by injectivity and the chosen size of p_ij; choose b to avoid at most m+n forbidden residues from the vertex forms. The CRT combines all these prescriptions into one fixed box lattice. Each prime dividing the lattice modulus has no local obstruction by construction. At any other prime p, each prime form rules out at most p² triples modulo p and there are strictly fewer than p forms, so their union cannot cover. The vertex address set is admissible at every odd prime: for p≤t it has at most two residues, and for p>t it has fewer than p sites.

Apply [Green–Tao, Linear equations in primes](https://annals.math.princeton.edu/2010/171-3/p08) with the [Green–Tao–Ziegler inverse theorem](https://annals.math.princeton.edu/2012/176-2/p11) to the prime forms after the fixed CRT substitution. Homogeneous coefficients stay pairwise nonproportional after substitution. Take a dilating box with d/T in [1,2], Q/T in [4K,5K], b/T in [1,2], where K=mn+2m+10. It has positive volume, the geometric inequalities hold throughout, and all forms are positive and of order T. The positive local factors give a positive leading constant for the prime solutions. Equivalently one may use the von Mangoldt main term and discard proper prime powers: for each fixed form their number of triples in the box is O(T^(5/2) log T), negligible even with log weights. Nonedges are divisible by their chosen p_ij and are larger than p_ij for large T; hence they really are composite. Same-shore differences are below H/2, and distinct cross differences have distinct lengths. This proves the theorem.

## A small actual-prime witness and the limit

For m=n=3 take d=6, Q=101, b=3559. The six site primes are (3559,3571,3583) and (3761,3797,3833). The cross lengths in odd-slot units, with H=137, are

```
101 119 137
 95 113 131
 89 107 125
```

Trial division leaves six prime labels; the three composite lengths are 7·17, 5·19 and 5³ in distinct rows and columns. This is an induced six-cycle, not a selection from a denser guard graph.

**Scope.** Nothing here makes the site primes consecutive or imposes a bounded-gap half-gap difference word. The parameters d,Q,b all scale. In particular this does not assert a six-cycle inside an actual fold-40 tape, improve the finite sharp spans, or establish the zero/palette exclusions required in [Chase–Hunter–Tao's deterministic Gilbreath analysis](https://arxiv.org/html/2607.08712v1#S1.SS4). What it does rule out is eliminating large guard graphs solely from their shape, wheel admissibility, and primality of the sites and labels. A successful exclusion must use additional information, such as the tape, consecutiveness, or a height bound.
