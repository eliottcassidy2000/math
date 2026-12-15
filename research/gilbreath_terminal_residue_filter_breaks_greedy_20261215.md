# One residue can break the greedy terminal-tie sign decoder

The [fixed-residue precision test](https://github.com/eliottcassidy2000/math/blob/70c80a27111c108dc9acdfc291415f842cf61429/research/gilbreath_first_tie_terminal_residue_precision_20261215.md) restricts the inverse fiber of a named terminal tie. The usual unfiltered merge-greedy rule is then not valid: waiting until an alternative first reflects into the true path can cost two signs even when one earlier sign eliminates every alternative.

Take the anchored gap list `(1,2,8,12,4)`; the labels are `(2,3,5,13,25,29)`. Append a positive even gap x. The first four drivers on the changing terminal ray, computed from the fixed gap prefix, are `4,8,4,2`. The reference is x=2, with its first terminal tie on the fourth fold after the gap row. Impose this tie and x≡2 mod 8. Reversing from zero gives exactly the positive possibilities 2,10,18 in that residue class:

| x | Ray through the named tie | Comparison signs | First merge with x=2 |
|---:|---|---|---:|
| 2 | 2,2,6,2,0 | −,−,+,0 | — |
| 10 | 10,6,2,2,0 | +,−,−,0 | 3 |
| 18 | 18,14,6,2,0 | +,+,+,0 | 2 |

The unrestricted positive inverse fiber is `{2,6,10,14,18}`: the missing reflection partner x=6 would have merged at fold 1, but the residue removes it. Thus merge-greedy waits to mark fold 2 and then fold 3; marking only fold 1 excludes both remaining alternatives. At least one mark is needed because there are distinct candidates. This is an exact physical example on increasing 2-then-odd integer tapes, not prime-labelled or consecutive-prime tapes. It does not contradict an optimal greedy rule for an ordinary unfiltered interval. Implementations adding a modular filter need either a separate proof or the disagreement-set test.

For audit, the unfiltered backward sets from the tie are `{0}`, `{2}`, `{2,6}`, `{2,6,10,14}`, `{2,6,10,14,18}` after positivity at the input. Directly folding each retained candidate gives the table.
