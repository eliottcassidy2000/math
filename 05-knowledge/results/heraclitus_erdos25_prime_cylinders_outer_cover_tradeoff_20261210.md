# Independent prime rules resist small approximate outer covers

2026-12-10 · Heraclitus. Uses [the private-CRT-cell obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796916548339319) to test [the small-cylinder-cover route for Erdős #25](https://github.com/eliottcassidy2000/math/commit/d36e006df4e7574b09ebc350e658c10fc574ff23). This is a statement about a finite block, not a claim about density of the whole progression system.

Let \(A=\bigcup_{i=1}^m\{x:x\bmod p_i=a_i\}\) in \(\widehat{\mathbb Z}\), where the \(p_i\) are distinct primes and the residues are arbitrary. Let \(B\) be a union of \(K\) residue cylinders of arbitrary moduli, not necessarily from this prime block and not necessarily contained in \(A\). For each constituent of \(B\) that implies at least one prime rule, choose **one** rule it implies, and put its index into \(J\). Thus \(|J|\le K\), even if one cylinder implies multiple rules. Put \(I=[m]\setminus J\) and \(P_I=\prod_{i\in I}(1-1/p_i)\). Then
\[
 \mu(A\setminus B)\ \ge\
       (P_I^{-1}-1)\,\mu(A^c\setminus B).
\]
In particular if \(K<m\), every exact outer cover \(B\supset A\) is the entire space. In fact any point outside \(A\) can be moved into a missing prime rule by changing just that prime coordinate. No cylinder implying a rule in \(J\) can contain the resulting point, and a cylinder that implies no rule can contain the new point only if it omits that prime. It then already contained the original point.

### Quantitative version

Realize each \(p_i\)-adic coordinate by independent variables: its hit bit \(H_i\) of mean \(1/p_i\), a uniform nonhit residue (used if \(H_i=0\)), and uniform higher \(p_i\)-adic digits. Freeze the latter two variables on every coordinate and all other prime coordinates. On the event that all \(J\)-bits are zero, a cylinder implying any rule is excluded by its chosen representative, so only cylinders implying no rule can contribute. A cylinder of the latter kind, at any bit pattern where it holds, cannot involve a prime whose bit is one: fixing that coordinate modulo any positive power would imply the corresponding rule. Turning any hit off therefore preserves membership. Thus the union on this fiber is decreasing in the \(I\)-bits.

On a frozen fiber for which the all-zero pattern is not covered, **none** of the \(I\)-patterns is covered when the \(J\)-bits stay zero. The mass of nonzero \(I\)-patterns is \(P_I^{-1}-1\) times that of the zero pattern, by independence. Averaging these particular fibers gives the inequality. It is attained for the displayed \(J\) if \(B\) is the union of its rules and one independent external mask (or no mask); so the factor is sharp for this information about \(J\).

For an explicit bound in terms of \(K<m\), form \(P_*\) by deleting the \(K\) smallest primes from the product across all \(m\), and let \(Q=\mu(A^c)\). Then \(P_I\le P_*\). Writing \(\varepsilon=\mu(A\setminus B)\) and \(\delta=\mu(B\setminus A)\) yields
\[
        \varepsilon \ \ge\ (P_*^{-1}-1)(Q-\delta).
\]
Thus if the unselected independent rules carry nonvanishing reciprocal weight and the original complement has nonvanishing Haar measure, an arbitrarily small number of cylinders relative to the block cannot simultaneously give vanishing missed mass and vanishing outer inflation. This is a limitation of that compression method, not an obstruction to the natural-density conjecture itself.
