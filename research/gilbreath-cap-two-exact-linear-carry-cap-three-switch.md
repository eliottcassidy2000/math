# At cap two, the integer carry is exactly a gated linear circuit

The [two-pass tent formula](https://github.com/eliottcassidy2000/abstract-structures/blob/422d52bfb9b76cdea50fdbe0b84b71ddc95a15a8/research/gilbreath-two-pass-lane-first-integer-carry.md) shows why parity alone does not recover actual absolute differences. For a full cumulative fold array, there is an exact cap-two extension of the binary Pascal lanes: retain **one high bit** per physical site, which evolves linearly once the parity tape is fixed. Cap three is the first point where conditional linearity genuinely fails.

Take f_0(i)=x(i), with the row registers f_j(i)=|f_j(i−1)−f_(j−1)(i)| and arbitrary specified initial states at i=−1. If all input and boundary values are in {0,1,2}, every state remains there. Write each state as p+2b (parity p, high bit b, so b=0 whenever p=1). For predecessor pairs (p,b),(q,c),

    p_out = p XOR q,
    b_out = (1−p)(1−q)·(b XOR c).

Indeed both-even predecessors reduce to |2b−2c|, both odd are forced to be 1 and subtract to zero, and mixed parity forces output 1. The mask (1−p)(1−q) is wholly determined by the parity boundary, which is computed by the usual Pascal recurrence regardless of all high bits.

## The exact moving-seam interface

Fix the input parities and initial-state parities. The unknown high bits of input or boundary sites with zero parity are independent choices in F₂ (site values 0 or 2). The resulting high bits at any marked output collection are an explicitly computable linear map of the free boundary bits, plus the known contribution of any pinned boundary bits. Run the displayed masked XOR rule on the chosen boundary source basis, or view the coefficient of a source as the parity of monotone directed paths from it to the output for which **every entered interior gate is even-even**. This gives an exact decoder for the cap-two moving seam: solve a linear system over F₂. The rank is the number of independent integer high-bit readings, not the number of routes or a parity-only rank estimate.

More generally every square minor is the parity of vertex-disjoint live path families between the named sources and sinks. Expand the determinant in characteristic two and exchange the two tails at the first meeting in a fixed topological ordering to pair all intersecting families; the unmatched families are the vertex-disjoint ones. In particular cuts and disjoint-path counts give necessary capacity tests but not sufficient ranks without their parities. A smallest cancellation example uses zero input and all even initial states, with the first register initially 2 and the second initially 0. The second-register output at i=1 is zero: two live paths from the marked 2 cancel. The physical subtraction there receives two equal 2s, so this cancellation is genuinely the carry, not a lost read.

## Why cap three is different

If values can reach 3, write a=p+2b and c=q+2d as before. For p=q the high bit remains b XOR d. For p=1,q=0 it is b(1−d), and for p=0,q=1 it is (1−b)d. At fixed p=1,q=0 all four assignments (b,d)∈F₂² are legal; their high outputs are 0,0,1,0. The four-corner XOR is one, which excludes every affine function of the physical high bits on this fixed parity fiber. Thus cap two is the maximal integer alphabet [0,H] on which the entire high-bit transfer is linear once parities are known.

The result is forward and inverse for the stated capped fold diamond. [A separate synchronization bound](https://github.com/eliottcassidy2000/math/blob/109d2729448e789d5cd4a9254d134371571deb13/research/gilbreath-integer-cascade-binary-flush-pascal-ones-budget.md) puts all registers into the binary alphabet after enough ones in a binary drive. Neither result says that an actual prime-gap tail is globally capped. A possible actual-prime use is to mark excursions beyond two as defects, then try to prove their live path contributions cancel at the first leading wall; that requires arithmetic information not present here.

### The nonlinear degree grows already in one pass

Take f_1(−1)=0 and every input odd, x(i)=1+2d_i with d_i∈F_2 arbitrary. Parity alternates. The high bit therefore satisfies b_(−1)=0, b_i=(1+b_(i−1))d_i on even i, and b_i=b_(i−1)+d_i on odd i (over F_2). At each even step the fresh variable multiplies the prior highest-degree part, while at odd steps the fresh XOR does not cancel it. Thus the reduced Boolean carry polynomial at i has degree floor(i/2)+1. This excludes uniformly bounded conditional polynomial degree already at cap three; it is not a time lower bound, since the recurrence still computes it in linear time.

## Archived comparisons

- [The degree-seven Moore/Pollock solid axes](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/05-knowledge/results/paley27_moore7_pollock_three_five_20261209/SOLID_AXES.md) separate local thresholds from any claimed implication between unrelated carriers. The cap-two-to-three transition here is an exact threshold in conditional linearity, not a Moore-graph classification.
- [Berggren's marked parent circuit](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/01-canon/theorems/THM-3357-berggren-three-branch-walsh-level-collapse-and-parent-circuit.md) recovers parent information only after keeping the relevant signed sectors. Here a parity fiber picks the allowed sectors before counting paths.
- [The forbidden Hamilton-path Lean packet](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/04-computation/lean/TournamentH7/TournamentH7.lean) keeps parity separate from exact counts. Our path parity does give an exact integer bit, because the small alphabet tells us which single missing bit it is.
