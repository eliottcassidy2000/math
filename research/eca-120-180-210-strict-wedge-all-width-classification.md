# Exact finite-wedge languages for Rules 120, 180, and 210

[Shannon's eight-rule seam census](https://github.com/eliottcassidy2000/math/blob/c9c36646c3952dc5e31f90c4aa45d7e4477d2ba3/research/rule30-eight-permutive-seam-controls-and-width22-classification.md) gave finite counts. All three nonlinear controls other than Rule 30 now have exact languages at every width. Use the same moving frame, with lowest index 0 the farthest appended 1, highest index w the old rightmost 1, and h the old bit immediately to its left. Read a candidate from the old endpoint towards the far endpoint, so its word is x_w x_(w−1)…x_0. Let F_0=0,F_1=1.

| Rule | All-width acceptance | Accepted trims of width w |
|---|---|---|
| 120 | No adjacent ones in the entire marked word, either h | F_(w−1) |
| 180 | x_(w−1)=0 and the initial run of ones in x_(w−2)…x_0 has even length, either h | (2/3)(2^(w−2)+(-1)^(w+1)) for w≥2; zero at w=1 |
| 210, h=1 | All words | 2^(w−1) |
| 210, h=0 | The initial run of zeros in x_(w−1)…x_0 has even length | (2^w+(-1)^(w−1))/3 |

Run length zero counts as even. The assays at width 22 are respectively 10946, 699050, 2097152 and 1398101. The proof is a sign-and-run invariant, not an extrapolation of the finite counts.

## Rule 120: absence of an adjacent product propagates inward

Write q_i=x_i x_(i−1). The moving update is x_i'=x_i XOR q_(i−1), with zeros at lower indices. If q_i vanishes at all phases, x_i can never toggle 1→0: that would require x_(i−1)=1 at the preceding phase. The finite prefix is a permutation orbit (triangular update), so without a down-toggle x_i is constant, and q_(i−1) also vanishes. Induct into the word. The first seam test is precisely q_w≡0, so all adjacent products vanish. Conversely no adjacent products makes the prefix fixed, with b=1,c=0 matching both seam gates for either h. With the two marked endpoint ones, the interior adjacent bits are forced zero, leaving the standard Fibonacci language. The w=1 and w=2 endpoints give 0 and 1, consistent with the formula.

## Rule 180: the parity of the rightward run of ones is invariant

Now p_i=x_i(1−x_(i−1)); update x_i'=x_i XOR p_(i−1). Let r_i be the parity of the consecutive run of ones starting at x_i and going toward lower indices; set r_i=0 if x_i=0. Then r_i=x_i(1−r_(i−1)). The invariant follows by induction in i: if p_(i−1)=1 then x_(i−1)=1,x_(i−2)=0, so r_(i−1)=1 and changing x_i does not change r_i. By the inductive hypothesis r_(i−1) is the same after updating.

In fact p_i vanishes throughout the orbit **iff r_i=0**. Sufficiency holds because p_i=1 implies a length-one run. For necessity if r_i=1 and p_i≡0, invariance forces x_i=1 forever and p_i≡0 then forces x_(i−1)=1 forever. Invariance of the run parities now makes the two parities 1,0 in alternating order toward the lower boundary. Proceed downward: constancy of x_(j+1)=1 forces p_j≡0; whenever x_j is forced 1 this forces x_(j−1)=1, and because the next coordinate is also now constant the process continues. This contradicts the lower zero boundary.

For the Rule 180 seam the first condition g(b,c)=1 is equivalent to b=1,c=0 at all times. The first stays fixed if the second is always zero, and x_(w−1)=0 remains zero exactly when p_(w−2) is identically zero, which is the run test above. The second seam condition is then automatic. Counting words of length w−1 with final bit 1 and initial ones run even gives the table: fix each even run length, let the following bit be zero and other nonterminal bits free, and include the all-one word if its length is even.

## Rule 210: complement dual, with a fixed separator

Complement prefix bits to z_i=1−x_i. The moving update becomes exactly the Rule 180 update on z. At the far endpoint x_0=1 permanently, so z_0=0 permanently. In the transformed update at i=1 the factor z_0 kills any lower boundary term, so the preceding run proof applies unchanged. Here the first seam condition is z_w(1−z_(w−1))≡0, automatic because z_w starts zero and its run parity is invariant. For h=1 the second gate is identically satisfied. For h=0 it asks that b=x_w stay one, equivalently z_w stay zero; this holds exactly when p_(w−1)(z)≡0, i.e. the zero-run of x before the old endpoint has even length. The free block of w−1 interior bits has (2^w+(-1)^(w−1))/3 such words by splitting at the initial run.

The common archive mechanism is the [guarded address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) together with [local comparisons on a marked seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) and [finite-permutation versus lasting lifts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). Rule 30 is not covered by the invariant: its OR drives sites even when the comparison would cancel the one-run mark. This still does not settle an all-width classification for Rule 30 or a stationary-center prize.
