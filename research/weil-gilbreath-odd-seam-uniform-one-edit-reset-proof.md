# The odd single-seam one-edit reset works at every odd period

[Gauss's proposed robust word](https://github.com/eliottcassidy2000/math/blob/136d35470f13c50ea4bc14c3cee3a26e5dfee898/research/gauss-gilbreath-odd-seam-one-edit-reset.md) is a synchronizing word after any single substitution or deletion for **every** odd m≥7. This is a universal upper bound, not an all-period optimality proof. Counting the displayed blocks gives length (m²+5)/2, consistent with the values 27,43,63 at m=7,9,11. The earlier note's length expression (m²+7)/2 differs from the length of its word by one.

Let m=2k+1 and let the target tape be w=(01)^k0. Label its phases 0,…,m−1. On a read, a phase advances by one if its requested bit matches, stays otherwise. Use integer lifts: a transition is nondecreasing and commutes with adding m. Put

    A=(10)^k 0,    V=00 A,    D=100 (10)^(k−1) 0,
    U=V D^(k−2) 100 A.

This is the same word as proposed, by collecting one trailing alternating pair in each block.

## One elementary reduction for edits

For a fixed starting phase, a flipped input letter produces exactly the same immediate phase as either the clean letter or the deleted letter. Any unchanged suffix preserves this equality. Also, deleting a letter can only lower the **lifted** final phase, by monotonicity. These are pointwise facts. They do not assert that, for arbitrary reset words, all phases choose the same of the two endpoints.

## Three block bounds

1. **Opening block.** The clean prefix 00 sends every phase to an odd phase. In any clean or once-deleted V, the last letter is 0; its image omits m−1, since that phase asks for 0 and its predecessor asks for 1. By the pointwise reduction this holds also after a substitution. The clean image of V is contained in the odd interval [1,m−4]: A sends 1 to 1, and each odd i≥3 to i−2. To check the latter, the alternating part of A starts by matching from odd i, advances until the doubled-zero seam, skips one wrong 1 there, and resumes matching to the end. At i=1 the alternating part ends exactly at phase 0 and the final 0 advances to 1.

2. **Repeated block.** Clean D sends odd i∈[1,m−4] to max(1,i−2), and even 2≤i≤m−3 to the same result as i−1. The first 100 sends odd i to i+2, while the adjacent even phase joins at the same phase after that prefix. The remainder has m−3 alternating letters followed by 0. For i=1 the alternating part ends at the doubled-zero seam and the final 0 advances to phase 1. For i≥3 that part crosses the seam once and skips exactly one symbol; its final odd phase i−2 ignores the last 0. Also D sends both 0 and m−2 to m−2: their 100 prefixes end at phase 1, from which the remaining alternating part reaches odd phase m−2 without crossing the seam. For the edited bound on an odd i∈[1,m−4], every once-deleted D contains (10)^(k−1) as a subsequence, since clean D contains (10)^k and deleting one letter can destroy at most one selected pair. Starting from phase 1, this forces at least m−3 advances, so the lifted endpoint is at least m−2. Monotonicity gives the same lower bound for all i≥1. The upper bound is the lifted clean endpoint m+max(1,i−2). Every deletion still ends in 0, so phase m−1 is absent. Thus an edited D from clean i lands in {m−2}∪[0,max(1,i−2)]. The flip case follows from the pointwise reduction.

3. **Closing block.** The word 100 sends {0,1,2,m−2} into {1,3}. By the opening calculation A sends both 1 and 3 to 1. Hence 100 A collapses all four phases.

## Induction and finish

After V and j clean D blocks, the clean image is contained in the odd interval [1,r], r=m−4−2j. For every single prior edit, its image is contained in [0,r+1]∪{m−2}. The opening bound is the base case (it omits m−1). For the induction, clean D on the older-edited set has the desired containment with r reduced by two, and the edited-D bound does the same for edits in the current block. This is needed only when r≥3. At j=k−2 we have r=1. The union of all earlier-edited possibilities is then contained in {0,1,2,m−2}; a clean closing block resets it. If the edit instead occurs in the closing block, the preceding clean image is already a singleton, which no deterministic continuation can split.

The length is (m+2)+(k−2)(m+1)+(m+3)=k(m+1)+3=(m²+5)/2. Independent prefix/suffix replay checked 1,374,254 inputs (clean, substituted, or deleted) over all odd m from 7 through 201, including a 20,203-letter witness at m=201.

The argument uses the [clean single-seam reset](https://github.com/eliottcassidy2000/math/blob/ac7a460a1d188e24d698f124350446a180bfd37b/research/gilbreath-single-seam-reset-unique-shortest-word.md) as a structural cue but never assumes that inserting arbitrary letters into a reset word preserves synchronization. The [noisy trace atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) distinguishes a missing report from a wrong one; here the scalar containment fits both without making their global images equal. [Finite-wheel guard placement](https://github.com/eliottcassidy2000/math/blob/540b824f76fd313cf12a3cb968ec576563327db6/research/gilbreath-every-periodic-parity-tape-has-a-wheel-reset.md) can place any such finite reset on sufficiently deep wheels, but does not supply the corresponding genuine consecutive primes. The lower bound for noisy synchronization at general m, and the uniform integer Gilbreath problem, are unchanged.
