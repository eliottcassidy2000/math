# The split ternary ranks: a binary shear is not yet affine

There is an indexing issue in [the through-height-seven table](https://github.com/eliottcassidy2000/math/blob/6d5c363cd1c109c8c30e11bf7706e6cab5133692/research/heraclitus-perfect-rotation-split-ternary-first-complete-rung-five.md). The new Hom bank belongs to the center at the first ordinary step from a C₂ companion, and acquires its full linear action only at the *following* step. This affects T=3,5,7, but not 1,2,4,6. With seed counted as zero, the audited table is **5,5,7,8,9,9,12**.

## The elementary check
For a centerless B and an abelian C,
\[
\operatorname{Aut}(B\times C)=\operatorname{Hom}(B_{\mathrm{ab}},C)
  \rtimes(\operatorname{Aut}B\times\operatorname{Aut}C).
\]
For C=C₂ the last factor is trivial. The Hom action in these rows is also trivial, because the existing factors are complete or perfect. Accordingly:
- T=3 has J×B₄×C₂ at G₄, hence J×F₄×E₃ at G₅, J×F₄×B₃ at G₆, and J×F₄×F₃ at G₇.
- T=5 has J×F₄×B₄×C₂ at G₆, hence J×F₄²×E₃ at G₇. The swap and B₃ appear at G₈, then F₃ at G₉, as in the [previous height-five table](./cauchy-split-ternary-fifth-height-first-complete-rung-nine.md).
- T=7 has J×W₄×B₄×C₂ at G₈. At G₉ the four characters (three of J, one of W₄) give central E₄, with F₄ now complete. At G₁₀ this E₄ acquires the single-axis B_(4,4) action. The two-axis tensor group is G₁₁, and the flip first enters at G₁₂; the cited completeness and factor-separation calculation then applies exactly as written.

Here E_d denotes C₂^d, B_d and F_d denote the one-axis group and its ordinary successor, and W₄=F₄²⋊C₂. Every new intermediate E_d has nontrivial center. The incomplete one-axis and preflip stages and the completeness of the terminal stages are the same as in the original calculation. This is not a new tensor computation; it makes the earlier calculation's input rung match the actual ordinary diagonal action. A useful mechanical test is that no GL_d action can appear on a new rank-d bank from Aut(C₂)=1.
