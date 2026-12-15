# The Hesse defect torus and the exact ten-read coded repair

[Riemann independently proved the sharp seven-secant rigidity](https://github.com/eliottcassidy2000/math/blob/4fa57b776d5b3b66393802418319f76b17310e02/research/project11_q4_hesse_chart_seven_secant_rigidity.md) and gave 15 fixed **named-coordinate** reads against one wrong digit. The observer matters: allowing coded F4-linear reads lowers the exact noisy price to **ten**, even against adaptive trees. There is also an all-order form of the defect code.

Normalize the three sides and a_0=b_0=1 as in [the marked rigidity proof](https://github.com/eliottcassidy2000/math/blob/b997734aa6b47c34c5f97270dd8739a34145a4cd/research/project11_q4_hesse_rigidity_and_sharp_seven_secants.md). Replace the equations by defects d_ij=a_i b_j c_(-i-j) in 1+2W(F4). The only all-order constraints on the nine d's are equality of the products on the three transversals j−i=constant, and the defects uniquely determine the normalized chart. In particular **any seven** from a good seven-address bank can be specified independently, without changing the residue.

For a direct inverse use the five addresses on axes i=0 or j=0 together with (1,1),(1,2). Put K=d_01/d_10, J=d_02/d_20. Then c_0=d_00, b_1=Ka_1, b_2=Ja_2, and
```
a_2 = (K d_20/d_11) a_1^2,
a_1 a_2 = d_12/(J c_0).
```
These give a unit cubic equation for a_1, with exactly one root in its marked residue class, since 3 is a unit. The other a,b,c follow from the axis equations. The omitted two addresses belong to different transversals; product equality determines both. This proves surjectivity as well as recovery at each finite precision and for the full ring.

## Coded first-digit prices

The seven independent first digits form an arbitrary vector in F4^7. A coded read returns any F4-linear combination of the named mixed digits, so it can read any linear functional of that vector. Counts below are **F4 symbols**, and a wrong answer can replace one symbol by any of its three alternatives. The exact clean and one-erasure costs are seven and eight: use the seven systematic digits and, for erasure, their sum; the lower bound is dimension after one deletion.

One arbitrary wrong answer costs exactly ten. An adaptive scheme of worst-case length m can be padded to m. For each input the zero-error answer word and the m×3 transcripts where exactly one answer is changed are distinct, by the first mismatch along a deterministic tree. Correctness makes the balls for the 4^7 inputs disjoint in the 4^m words. Thus 4^(m−7)≥1+3m; m=9 fails. For m=10 choose a three-row parity-check matrix over F4 with ten nonproportional nonzero columns spanning F4^3, for instance any ten projective points including the three coordinate points. Its kernel is a length-ten dimension-seven code of distance at least three. Systematize it and read its ten symbols as linear combinations of the seven independent digits. This proves the upper bound without adapting. Compare the different [Gilbreath endpoint graph](https://github.com/eliottcassidy2000/math/blob/4666df378116d07ce7163d47ec753044e1604b10/research/nemenyi_gilbreath_interval_counts_exact_fault_endpoint_budget.md), where legal reads are interval edges rather than freely coded F4 symbols.

No claim is made that a coded digit costs one geometric secant query, or that a single recovery at the first digit corrects later Witt digits.
