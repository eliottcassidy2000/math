# When a binary drive flushes the integer carries of a whole cascade

[The exact two-pass tent](https://github.com/eliottcassidy2000/abstract-structures/blob/422d52bfb9b76cdea50fdbe0b84b71ddc95a15a8/research/gilbreath-two-pass-lane-first-integer-carry.md) shows that a residue cannot generally replace an integer carry. For a binary driving segment there is a uniform, explicit **integer reset criterion** for arbitrarily many passes. It uses Pascal row support, not a repeated factor of two at each pass.

Let x(i)∈{0,1} be the driving tape and f_0=x. Run k successive cumulative absolute-difference passes

    f_j(i)=|f_j(i−1)−f_(j−1)(i)|,   1≤j≤k.

Assume all k initial boundary states are nonnegative integers at most H, H≥2. Let w_j=2^popcount(j). Then after the segment has supplied at least

    N(k,H) = k(k−1)/2 +(H−1) Σ_(0≤j<k) w_j

ones, **every actual state is binary**. From that point all future binary-driven transitions are exactly the marked Pascal XOR cascade; no integer magnitude remains. In particular if k=2^a the sum is 3^a, so the height-dependent budget is (H−1)k^(log_2 3). Any binary drive with infinitely many ones eventually flushes every fixed finite number of bounded passes. H=1 is already binary before reading anything.

## A forward use of the sparse inverse

The integer states stay at most H because |u−v|≤max(u,v) for nonnegative u,v. If f_j is already binary on a segment, its ones drive the next state down by one each while above one; zeros leave it unchanged. Thus H−1 ones of f_j suffice to make f_(j+1) binary from any bounded state.

To guarantee those ones from the original drive, put p_j(i)=f_j(i) mod 2. In F₂, p_(j−1)(i)=p_j(i)+p_j(i−1). Iterating gives for i≥s+j within a stage beginning at s,

    x(i) = XOR_(ell⊆j) p_j(i−ell),

where ell⊆j means binary submask. All sampled addresses lie in that same stage. This row has exactly w_j terms. Count incidences over all x(i)=1 from s+j onward. Each requires at least one actual p_j bit equal to one, and each such bit can contribute to at most w_j source ones. On a stage where f_j is binary, p_j=f_j. Therefore j+w_j(H−1) source ones guarantee H−1 actual driving ones for the next layer, after discarding at most j source sites at the stage boundary. Start with f_0 binary. Give stage j its own consecutive segment ending when that quota is reached; the previous layers remain binary. Sum the quotas. The identity Σ_(j<2^a) 2^popcount(j)=3^a follows either by binomial expansion or by the two high-bit cases with weights 1 and 2.

## Why the Pascal support factor is a real worst case locally

For a specified j choose the binary f_j tape to have isolated impulses spaced strictly more than j apart, with zero initial histories. Define the lower streams by successive XOR differences, f_(j−ell)=(1+shift)^ell f_j for ell=1,…,j. Since all these lower streams and states are binary, they are exactly the corresponding integer cascades. Each impulse now creates w_j original source ones, on disjoint translated Pascal supports, while the next register sees only the single impulse. Initialized at H, it really needs H−1 impulses to enter [0,1]. This proves sharpness of the per-stage conversion factor w_j when lower layers are already binary. It does **not** assert that the summed uniform budget or its boundary pads are jointly sharp. A deterministic replay also checked 4,480 bounded initial-state/tape cases through 20 layers.

The result only certifies binary-driven segments. For actual prime half-gaps an input ≥2 may reintroduce a carry, and infinitely many ones interspersed with such inputs do **not** meet this hypothesis. A next prime-facing test is to show that some weaker marked slack condition at a cut substitutes for a fully binary drive; the tent example rules out using residues alone.

## Three archived structures

- [Berggren's parent-circuit Walsh collapse](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/01-canon/theorems/THM-3357-berggren-three-branch-walsh-level-collapse-and-parent-circuit.md) counts three actual branches per level with parity addressed. Here the exact ternary factor arises differently: one contribution on a zero address bit, two on a marked bit in the Pascal inverse.
- [Pollock's ternary solid axes](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/05-knowledge/results/paley27_moore7_pollock_three_five_20261209/SOLID_AXES.md) separate the local residue budgets from assertions about actual integer representations. The binary-flush budget likewise raises an exact local condition without pretending the prime tape satisfies it.
- [The Hamilton-path Lean packet](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/04-computation/lean/TournamentH7/TournamentH7.lean) marks parity as a separate necessary property from forbidden exact counts. Here parity is sufficient to replay the carry-free regime only after independently proving entrance into it.
