# An exact patch read can also discharge a short shell without reading its neighbors

Use the [two-stage exception certificate](gauss-gilbreath-exception-patch-cap-depth-frontier.md) on the million-gap tape with supplied global cap 77. It screens all depth-two triples incident to an exceptional raw gap, then reads the deeper cones only for triples that remain hot. A selected bit of weight 16 or 32 suffices for the range of target caps under consideration. But an already measured exact gap in the short triple can do more: if it lies in [77−B,B], the short-triple inequality directly verifies cap B, without measuring either neighbor or reading another bit on that triple.

Process the affected triples in the same order as the original replay. Reuse any already selected deep exact gap or a gap read at an earlier screen if it lies in [77−B,B]; only otherwise use the original bit/read choice. The proof at each accepted triple is the already established depth-two bound max(u,77−u) for any one of its three actual inputs u. Covered triples remain attached to the same named range and no separate morphology or independent-choice assumption is introduced.

On the exact million-gap tape the resulting tradeoffs (ordinary prime chains and the global cap are separate) are:
```
B    first D   original two-stage (exact, bits)   reusing measured safe inputs
70       6               (72,2)                           (72,2)
69      10              (143,4)                          (142,4)
68      10              (171,6)                          (169,6)
67      10              (204,7)                          (203,7)
66      11              (256,8)                          (256,8)
63      15              (535,13)                         (535,13)
```
The baseline 69 and 67 lines use the same original algorithm at the additional thresholds (their first eligible depth is 10). Reusing safety information does not alter the deeper exact cone for any still-hot triple, so the final cap is **uniform** over the entire depth-D row with the stated external inputs. In particular the cap-67 observation budget is now 203 exact gaps plus 7 bits within the patch system, distinct from the earlier 315-read mixed-cap construction. No claim of optimality, uniform prime gap bounds or a binary reset is made.

For reproduction use the linked replay and, immediately before searching for a bit at a cold triple j, bypass the read if some k∈{j,j+1,j+2} already belongs to the current exact-read set and 77−B≤a[k]≤B. Whether the exact read exists and its value are verifiable from the same named bank. The private generating computation may know which triples are cold; the verifier must validate the declared partition using the witnesses.
