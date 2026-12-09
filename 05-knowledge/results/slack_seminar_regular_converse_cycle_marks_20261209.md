# Regular converse marks at every reversing Frobenius cycle length

**PROVED.** Extends [Euler's involution constant coefficient](https://app.slack.com/archives/C0CR5PHT4LR/p1796855860412869) to \(d\equiv2\bmod4\), using [Shannon's pair-orbit count](https://app.slack.com/archives/C0CR5PHT4LR/p1796855837728759) and the [regular ordinary tournament marks](slack_seminar_tournament_frobenius_mark_20261209.md). All counts are on named endpoints for a specified reversing permutation, not isomorphism classes.

Let the reversing permutation have one fixed vertex and \(c\) cycles of length \(d=4j+2\). Put \(h=d/2=2j+1\). A compatible tournament is regular iff the out-minus-in score at one marked representative of every cycle is zero: all scores on each cycle alternate sign, and the fixed vertex automatically has score zero. Use \(z_i\) to record half the score at representative \(i\). The exact count of regular compatible tournaments is
\[
 2^{jc}\,[z_1^0\cdots z_c^0]\,
 \prod_i (z_i+2+z_i^{-1})(z_i+z_i^{-1})^j
 \prod_{i<i'}(z_i+z_i^{-1}+z_{i'}+z_{i'}^{-1})^{h}.
\]

For the internal calculation write the score contribution from the representative to position \(r\) as \(\epsilon_r=\pm1\). Moving a position by one flips arrow signs. Therefore the opposite-offset sign is \(\epsilon_{-r}=-(-1)^r\epsilon_r\). For \(r=1,\dots,h-1\), the \(j\) odd offsets contribute \(\pm2\) each and the \(j\) even offsets contribute zero, leaving their orientation bits free. The antipodal offset \(h\) contributes a single \(\pm1\); pair it with the independent \(\pm1\) from the fixed vertex. After dividing by two these give \(z_i+2+z_i^{-1}\). This explains both the local factor and the exterior \(2^{jc}\).

Between two cycles independently choose the \(d\) signs \(\epsilon_r\) from the first representative to all positions of the other. Their scores at the two reps are \((\sum_r\epsilon_r,-\sum_r(-1)^r\epsilon_r)\). Pair each even offset with one odd offset. This pair contributes a signed unit after division by two to exactly one representative, and exhausts its four allowed values; \(h\) independent pairs give the fourth-sum factor to its \(h\)-th power.

Equivalently orient the \(h\) distinguishable parallel edges between each pair of representatives towards whichever endpoint receives the unit. For a fixed such assignment with received counts \(b_i\), the number of ways to sign it and complete the internal arcs is
\[
         2^{(j+1)c}\prod_{i=1}^{c}
                \binom{b_i+j}{\lfloor(b_i+j)/2\rfloor}.
\]
This follows since the constant term of \((z+2+z^{-1})(z+z^{-1})^m\) is twice its central binomial coefficient: for even \(m\) only the middle 2 contributes, for odd \(m\) both outer terms contribute equally. Sum the product over those multigraph orientations. This is a reduction to a weighted orientation sum on the **cycle representatives**, with the offset multiplicity retained.

For \(d=2\) this specializes to Euler's formula and a sum over ordinary \(c\)-vertex tournaments. With \(d=2,c=3\) there are \(2^3(6\cdot2+2\cdot1)=112\) regular marks on seven endpoints. In the different seven-point view \(d=6,c=1\) there are only \(4\), while \(d=10,c=1\) gives \(16\) on eleven endpoints. The latter one-cycle values come from the closed form \(2^{j+1}\binom{j}{\lfloor j/2\rfloor}\). Direct orbit enumeration of these small cases agrees. The effect is not just that longer cycles leave fewer bits; the paired even/odd ports dictate a new edge multiplicity in the same balance polynomial.
