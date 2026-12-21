# Four checks still suffice through width 256

Apply the [minimum clean-bank contraction and edge-color criterion](./gilbreath-lucas-k4-four-optimal-parity-checks.md) at the next dyadic widths. Exact rooted-tree DP gives:

|Width|Tables|Inclusion nodes|Least possible maximum degree|Fewest extra checks|
|---:|---:|---:|---:|---:|
|4|5|7|2|3|
|8|12|18|3|3|
|16|27|41|4|3|
|32|58|88|5|4|
|64|121|183|6|4|
|128|248|374|7|4|
|256|503|757|8|4|

The final two rows still fit four parity positions but cannot use only the six weight-two K4 edge labels. Balanced 7- and 8-edge colorings give total-incidence upper bounds 529 and 1128 respectively: use one weight-three label on a class of size 35 at width 128, or two such labels on classes of size 62 at width 256. The incidence bounds are not asserted optimal.

At width 32 both arities *are* sharp: use six equitable colors, three of size ten and three of size nine. Assign the three larger colors to the three edges of a K4 triangle. Check sizes are 29,29,29,27. Every original bit participates twice, meeting both the total lower bound 114 and maximum lower bound ceil(114/4)=29.

To reproduce, take the linked script from `function sig` through the definition of `feasible`, stopping before `if(U.length`. Replace the loop limit 128 by `2*s` and the call `sig(64,j)` by `sig(s,j)`. For s equal to each displayed width, use the first D for which `feasible(D)` returns true. The required checks are the least r with 2^r−r−1≥D. The degree pattern is a finite census, not asserted for all widths.
