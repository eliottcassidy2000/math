# Universal selector stress test: change the intercept, then change the tail language

Starting point: [the signed-child 42-clock](../signed_children_14_42_poset_20261207/README.md), whose fixed one-contact representation failed at the second-generation intercept 37. This pass uses a falsifiable loop: specify what is fixed, relax exactly one condition, start with the old counterexample, and only then test another generation. A positive witness is a literal tournament; a failed search is not an impossibility theorem. Chan–Pak remains open.

## Trial 1. The intercept need not be a count of the underlying core

Use the [inherited multicontact spacer formula](../h25_children_f1_hecke_20261130/CHILDREN.md). Start with core C, s linearly ordered spacers, and terminal z, all in dominance order. Reverse z's comparisons to the subset X of C. For s≥1 the count is
    B+A·2^s, with B=H(C)−2E and A=R_even+R_odd.
Here R_even and R_odd sum H(C−V(P)) over paths P starting in X with even and odd vertex count, respectively. E restricts the even terms to those ending in X too. This follows from the [odd-cycle packing expansion](https://arxiv.org/abs/2307.05569): new cycles share z, and “empty spacer subset” is disallowed exactly when an even core path ends in X. A one-contact setup has E=0, so it accidentally identifies B with H(C).

Take masks [2,44,9,17,39,77,31] and X={0,3}. The exact profile is
    H(C)=71, R_even=68, R_odd=100, E=17,
so the family is **37+168·2^s**. This fills the previous missing type 37+21·2^(k+2) by setting s=k−1 for every k≥2. It does not contradict the older impossibility for H(C)=37 with an odd-21 response. The underlying count has changed; the signed intercept has not.

## Trial 2. Grow the bank by targeting the next failed branch

At depth d the descendants of h_k=9+21·2^k have target B+21·2^(k+d), where
    B=1+8·2^d+2j, 0≤j<2^d.
Use a seeded core sampler, score a candidate contact set by matching its intercept B and the odd part 21 of A, and prefer smaller v₂(A). Record witnesses rather than only counts. A second pass mutates one or two old arcs of the earliest successful charts rather than resampling uniformly; this filled two more later targets.

| Depth | Exact profiles found | Scope |
|---:|---:|---|
| 0, 1 | 1/1 and 2/2 | earlier signed fork |
| 2 | 4/4 | complete for all k≥2 |
| 3 | 8/8 | complete for all k≥3 |
| 4 | 14/16 | B=143,155 not found in this pass |
| 5 | 31/32 | B=293 not found; these are target witnesses, not paths through the missing depth-4 parents |

All listed later witnesses work at every k≥3. The test retained core size at most nine, and is not exhaustive. The complete depth-three tree is a genuine uniform statement: each node chooses a bounded core and a clock shift; its terminal and a common unbounded transitive segment can be retained across each transition, while a bounded core and a bounded number of spacers are changed. It does not mean independent edits commute or that every intermediate board lies between the endpoint heights.

There is also an all-order budget constraint on staying in this chart. For B>0, R(C,r)≥H(C) (every genuine directed path qualifies), so A≥|X|H(C)≥|X|B. At depth d with at least one spacer, A≤21·2^(k+d−1) and B>8·2^d. Thus |X|<21·2^(k−4). In particular a universal extension of this family from k=2 cannot be obtained just by supplying more than five backward terminal contacts. The core may still grow, or one can change the return law.

## Trial 3. Program the spacer word rather than just its length

Keep C and X fixed, and write a bit w_j=1 when z beats the j-th spacer (in the transitive order). Start at H_0=H(C)+2(R_even−E). Let U_n be the first n bits interpreted in ordinary binary order and let H_n be the full current tournament count. Appending a spacer gives:
- bit 1: U_{n+1}=2U_n+1, and H_{n+1}=H_n;
- bit 0: U_{n+1}=2U_n, and, for n≥1,
    H_{n+1}−H_n = A·2^n + H(C)(U_n + [U_n odd]).
For an initial 0, the increment is 2R_odd.

To prove the recurrence, separate new odd cycles through z according to whether they visit C. For those visiting the core, the appended zero is the last chosen spacer, and either parity of subset of n earlier spacers has 2^(n−1) choices. Each produces a cycle weight 2. For those wholly in the tail apart from z, each old 1 at i≤n−1 contributes 2^(n−i), and the adjacent old 1 at i=n contributes 2, giving U_n+[U_n odd]. The untouched C multiplies those contributions. Appending a 1 cannot close a new cycle; the spacer's comparisons to old vertices other than z point into it. This gives an exact two-register decoder, not a monotonicity heuristic.

**Backsolve from the target.** For fixed C,X,n and a prescribed nonzero increment Δ, a zero-append branch requires
    q=(Δ−A2^n)/H(C) ∈ {0,2,4,…,2^n}.
Its predecessor address is one of q,q−1 that lies in [0,2^n−1]. Check those at most two words in the forward formula. This makes target-directed search smaller without assuming the address corresponding to the right count exists. In particular the two signed increments H_n−1 and H_n+1 cannot both be obtained with the same C,X,n when H(C)>1, even if the old address can be changed without changing H_n: the two increments would differ by 2 but both lie in one residue modulo 2H(C). Some other part of the interface must change.

**A second exact obstruction.** Read the zeros as the integer address Z=Σ_(w_j=0)2^(j−1). The words 10^(n−1) and 0^n have consecutive addresses in that order. Their count difference, latter minus former, is 2R_odd−H(C)2^(n−1) for n≥2. It is eventually negative. Thus a binary address can run to the next integer while the physical height jumps backwards by an unbounded amount. An intermediate-value argument on that address order is invalid.

**Positive alternative calibration.** For a fixed prefix 1^i followed by 0^j with i,j≥1, summing the recurrence gives
    H = H_0+H(C) + (2^i(A+H(C))−H(C))(2^j−1).
On the intercept-37 core, i=1 gives 407·2^j−163. This is an actual second clock (e.g. 651,1465,3093); the appearance of −163 is not a claim about Heegner numbers.

## Trial 4. Can a fixed bank become universal by arbitrary products?

No, if its numerical generators are a finite number of uniform spacer rays B+A2^s and finitely many isolated seeds. The multiplicative closure is still subpolynomial: it has at most exp(O(sqrt(log X))) distinct values at most X.

Disregard 1 and assign every positive generator g≥2 a weight floor(log₂ g). Exponential growth implies a uniformly bounded number D of different generators per weight. Every product at most X has a representation of total weight at most log₂ X. Overcount by D-coloured partitions. With t>0 their generating bound has logarithm at most
    D Σ_(m≥1) 1/[m(exp(tm)−1)] ≤ Dπ²/(6t).
The number at total weight at most L is therefore at most exp(tL+Dπ²/(6t)); take t proportional to L^(-1/2). This covers arbitrary ordinal joins, not arbitrary marked composition of the generators. It rules out “find the right finite bank, then just multiply” as a route to full coverage.

**Next falsifiable target:** use the two-candidate inverse above with a changing core or clock, not a fixed program counter alone, at the missing depth-4 intercepts 143 and 155. A successful move should retain the response for one additional target-selected continuation, not just land at the present count.

Replay: python -B replay.py witnesses.json. The retained bank has 60 exact profiles, each checked via literal possible separator placements and independent full Hamiltonian subset DP for three spacer lengths, plus 252 direct checks of mixed words. The seeded samples were 14,000/25,000/18,000 labelled cores at orders 7/8/9 followed by 17,482 distinct small mutations. The verified witness packet is [witnesses.json](witnesses.json).
