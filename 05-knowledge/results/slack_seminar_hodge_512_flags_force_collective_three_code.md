# A third 512-flag pattern requires a collective three-dimensional code

December 10, 2026. Complements [the decomposable-selector realization theorem](slack_seminar_hodge_prescribed_decomposable_dual_flags_20261210.md), [Hadamard's two geometric patterns](https://app.slack.com/archives/C0CR5PHT4LR/p1796936946810799), and [the rank-four projector obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796936936127559).

In the rank-six volume-dual bivector model write \(e_{ij}=e_i\wedge e_j\). Take
\[
 U=\langle e_{12},e_{13},e_{14},e_{23}\rangle,\qquad
 W=\langle e_{12},e_{13},e_{14}+e_{23}\rangle\subset U .
\]
The two spaces have the same support \(\Omega\), of size 512, on the 651 test planes. The only dimension-three subcode with support exactly \(\Omega\), even allowing all ambient codewords, is W. Its simple words span dimension two, so this exact rank-three pattern cannot arise from a collection of rank-four projection charts. The same 512 flags *are* geometrically realized with defect dimension four by the coordinate space U. This does not claim impossibility of a collective geometric rank-three realization.

## The complement and the only code with three independent readings

An outside flag annihilates W precisely when its Plücker bivector \(x\) satisfies
\[
 x_{12}=x_{13}=0,\qquad x_{14}=x_{23}.
\]
For a decomposable \(x\), the Plücker relation on 1234 makes \(x_{14}x_{23}=0\), so both must be zero. Hence outside flags are precisely those annihilating U. Their simple wedges span \(U^\perp\): the eleven coordinate wedge vectors outside those four entries are all available. Thus the shortened code consisting of every ambient form supported inside \(\Omega\) is exactly U.

Within U the only rank-four words are the four with both \(e_{14}\) and \(e_{23}\) coefficients one, by the same Pfaffian; all other nonzero words are rank two. The four rank-four words form the nontrivial coset of \(\langle e_{12},e_{13}\rangle\) in W. With three rank-two and four rank-four words, W has support \((3\cdot256+4\cdot320)/4=512\). Any dimension-three subspace of U with that support must likewise have four rank-four words, therefore it contains all four, whose linear span is W. This proves uniqueness and shows why the selector obstruction survives even if one varies the presentation while preserving the flags.

Finally U is coordinate and so is its annihilator. The realization theorem therefore creates exactly the same flags with defect dual U. To realize W itself, a proof must supply at least one detector outside the span of its simple words; selecting another rank-four projection cannot do it.
