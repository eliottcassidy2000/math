# Variation, inheritance, and superfecundity in the Collatz tournament

2026-12-02. Exact inverse-tree statements, not a termination proof. This extends the [unit-contact crowding argument](../collatz_unit_contact_crowding_20261202/README.md) and the [ordered SCC tournament encoding](../collatz_scc_tournament_rewrite_20261202/README.md). Compare [Krasikov–Lagarias's difference-inequality method](https://arxiv.org/abs/math/0205002) for counting the basin of 1; our finite-depth result concerns how much state is needed to reproduce exact labeled histories, not the density of that basin.

## Variation: there are two ways to describe one branch

For an odd positive root x prime to 3, let a range from 1 through 6. An admissible child y=(2^a x−1)/3 is a positive odd integer prime to 3. These children reverse a shortcut segment of length a, ending at the first odd successor x. Because 2 generates the units modulo 9, exactly two a work: one with y=1 mod 3 and one with y=2 mod 3. Hence the binary slot ("which residue does the child have?") is always available, but its physical port ("how many shortcut steps does it take?") varies with x mod 9.

| Parent mod 9 | Cost to child 1 mod 3 | Cost to child 2 mod 3 |
| ---: | ---: | ---: |
| 1 | 2 | 4 |
| 2 | 1 | 3 |
| 4 | 6 | 2 |
| 5 | 3 | 5 |
| 7 | 4 | 6 |
| 8 | 5 | 1 |

For instance 5 and 11 have the same residue mod 3; their two pairs of ports are (3,5) and (1,3).

## Inheritance: optimal memory for depth r is mod 3^(r+1)

For r≥1 the complete depth-r inverse tree with each edge labeled by its shortcut cost agrees for two odd positive roots x,x' if and only if x=x' mod 3^(r+1). The tree retains occurrences rather than identifying a repeated integer, so the statement does not assume there are no other cycles. The labels suffice without telling the observer the child residues.

At depth 1, even the *unordered* pair of exponents distinguishes the six unit residues modulo 9 by the table. For the induction, matching edge labels match the children uniquely, and for each matched a we have
\[
y'-y=2^a(x'-x)/3.
\]
Thus matching all subtrees of depth r−1 is equivalent to congruence of the children modulo 3^r, or of the parents modulo 3^(r+1). This proves both directions. In particular any exact tournament chart, however designed, that predicts all these labels through depth r must have at least 2·3^r different root states; that bound is attained. There is no fixed finite exact chart for all depths. The same obstruction applies to a chart invariant under rooted tournament equivalence, provided it predicts these particular costs; it does not rule out ranking with less information.

An optimal tournament chart is an ordered SCC word over three letters, for instance a singleton, directed triangle, and a strong 5-vertex tournament. Encode the r+1 base-three digits of the residue, low digit first, by those SCCs. Their order is intrinsic to the unlabelled tournament. The first digit is 1 or 2, giving exactly 2·3^r possible boards. At a branch use the first two digits to choose the port a, and compute the new, one-digit-shorter board by the exact multiply–subtract–divide formula. This stores one additional ternary digit per generation of lookahead, dual to the prior forward encoding where successive parity probes consume binary precision. This is an auxiliary arithmetic chart, not a new claim that ordinary Hamiltonian path counts distinguish its words.

## Superfecundity: binary per root, six letters across roots

There are 2^r branch histories above every root. Above 5 they are 2^r *different integers* at each depth, by the unique forward odd successor and by nonrecurrence of 5. Merely retaining the unweighted binary tree makes all roots look identical. Across the 2·3^r root classes, however, **every one of the 6^r possible exponent words appears exactly twice**.

For a proof, read an exponent word backward algebraically using g_a(y)=(3y+1)/2^a, computed modulo the appropriate powers of 3 (2 is invertible). For a specified word a_1,...,a_r, the composition g_(a_1)∘...∘g_(a_r) has slope 3^r/2^(a_1+...+a_r). Thus the terminal residue y=1 or 2 mod 3 gives exactly two distinct root classes modulo 3^(r+1). Every intermediate residue is a unit because g_a(y)≡2^(-a) mod 3. Conversely take a positive odd representative of either root class. The inherited congruences force all divisions to be integral, all children to be odd and positive, and every child to be prime to 3. This proves that the two classes are also sufficient.

Consequently for a uniform root class and uniform binary branch choices, the costs are *independent uniform draws* from {1,...,6}, despite deterministic inheritance at a fixed root. The exact averaged depth polynomial for the count by total shortcut cost is
\[
\mathbb E_x\sum_{\text{depth-r histories}}z^{\mathrm{cost}}
=\left[\frac{z+z^2+\cdots+z^6}{3}\right]^r.
\]
In the limit the nested root cylinders give a continuous bijection between infinite exponent words and (a 3-adic unit root, an infinite binary child-residue word), with continuous inverse: determining the first r exponents needs just the root mod 3^(r+1) and the first r child bits. Conversely the residues from the nested cylinders determine the root, and the next exponent determines the preceding child residue via g_a mod 3. This statement is about 3-adic units, not a claim that every infinite word is rooted at a positive integer.

The same distinction explains why the previous unit-contact construction hit a limit: every generation doubles the number of histories, yet a common stock of translations forgets order. A varying move frame could store that order, but to provide a proof of termination it must do more than faithfully represent all inverse histories. In particular, the exact averaged cost law does not supply a descent for any prescribed integer. The next test is whether a compressed state can preserve a one-sided descent certificate while intentionally discarding most of the exact port schedule.

Replay: node replay.js checks all 46,656 exponent words and 1,458 root classes at depth six, along with all lower depths and the averaged count polynomial.
