# Stability of sparse square-sum packets: the mod-8 obstruction is a marked pairing

[Chase's square-sum theorem](https://people.maths.ox.ac.uk/~chase/a%2Bb.pdf) gives the sharp 3/8 density for two arbitrary packets. His Proposition 5.1 classifies the corresponding weighted mod-24 extremizers. Combine it with [the uniform modular closing estimate](slack_seminar_square_sum_modular_closing_test_20261209.md) to get an integer stability theorem and a restriction on the *relations among several* dense packets.

Write \(T_x=\{n\in[1,N]: n\bmod8\in\{0,1,5\}+x\}\) for \(x\in\mathbb Z/8\). Let \(E(A,B)\) count ordered pairs with square sum (diagonal inclusion changes this by only \(O(\sqrt N)\)).

**Stability.** For each \(\rho>0\) there exist \(\delta,\eta>0\) such that, for large N, if \(|A|,|B|\ge(3/8-\delta)N\) and \(E(A,B)\le\eta N^{3/2}\), then for some x
\[
 |A\triangle T_x|+|B\triangle T_{5-x}|\le\rho N .
\]
In particular, asymptotic extremal sparse pairs overlap in \(N/8+o(N)\) vertices, since \(T_x\cap T_{5-x}\) is exactly one residue mod 8 for every x. This gives a strict improvement over 3/8 for *disjoint* packets: there exist fixed \(\delta,\eta>0\) such that disjoint packets of both sizes at least \((3/8-\delta)N\) have at least \(\eta N^{3/2}\) ordered square-sum pairs. It does not identify the sharp disjoint threshold.

There is a further packet-level consequence. Take any collection of packets of size at least \((3/8-\delta)N\), and join two packets if their square-sum rectangle is sparse at the above \(\eta\) scale. For a sufficiently small fixed \(\rho\) (and δ,η chosen accordingly), this graph is **bipartite**. In fact each connected component with an edge alternates between two uniquely marked residue templates \(T_x,T_{5-x}\): the label is unique since distinct templates differ on at least two complete residue classes. The labels have opposite parity on every edge. In particular three such packets cannot have all three cross rectangles sparse. This is a statement about actual rectangles; the family of arbitrary admissible Pósa closing pairs need not itself be a rectangle.

## Stability lift

Let \(a,b\in[0,1]^{24}\) denote the actual densities in the mod-24 classes. They are independent of the finer modulus below. For a fixed error parameter \(\epsilon>0\), choose the closing-test modulus M divisible by 24 (include 24 when choosing the common multiple of the major-arc denominators). Let \(w_A(i),w_B(i)\) be the densities in the mod-M classes, and \(r_M(s)=\#\{z\bmod M:z^2=s\}\). By the direct modular estimate and the lower bound \(1/(2\sqrt{a_0+b_0})\ge1/(2\sqrt{2N})\) on physical pairs \(a_0,b_0\),
\[
 M^{-2}\sum_{i,j\bmod M} w_A(i)w_B(j)r_M(i+j)
 \ \ll\ E(A,B)/N^{3/2}+\epsilon+o(1).
\]
The \(o(1)\) is for fixed M, using class sizes \(N/M+O(1)\).

Chase's Lemmas 3.3 and 3.4 and Parseval bound this modular expression below by
\[
 \frac1{24}\left[
   \sum_{t\bmod24}(a*b)(t)r_{24}(t)
    -\frac1{\sqrt5}
      \sqrt{\sum_i a_i(1-a_i)\sum_i b_i(1-b_i)}
 \right]+o(1).
\]
Here the convolution on \(\mathbb Z/24\) is normalized by 1/24. The fixed-modulus o(1) just reconciles average-of-fine-class densities with the actual coarse densities. For clarity, the frequencies factoring through mod 24 give the first term exactly with projected densities. On the complement each normalized complete quadratic multiplier has modulus ≤1/√5; the squared Fourier mass of each weight on that complement is bounded above by the average coarse-bin variance, since a weight in [0,1] has squared value at most its value.

Now suppose stability fails along a sequence whose sizes are at least \((3/8-o(1))N\) and whose ordered pair count is \(o(N^{3/2})\). Pass to limits of the two mod-24 density vectors. The bracket is ≤0 in the limit since the upper bound holds for every fixed \(\epsilon>0\), always using the same coarse vectors. Both limiting coordinate sums are ≥9. By Chase's Proposition 5.1 the bracket is ≥0, with equality exactly at lifts of \(\{0,1,5\}+x,\{2,5,6\}-x\) mod 8. The second pattern is \(\{0,1,5\}+5-x\). Coarse densities converging to these 0/1 vectors imply the claimed symmetric difference distances divided by N tend to zero, a contradiction.

As an explicit lower-bound control for the as-yet-unstated sharp disjoint threshold, there are disjoint square-sum-free rectangles of density 11/32 on both sides: use the two mod-32 lists
\[
 \{0,1,4,5,8,12,16,20,21,24,28\},\qquad
 \{2,6,7,10,14,18,19,22,23,26,30\}.
\]
The check is direct against \(\{0,1,4,9,16,17,25\}\), the square residues mod 32. Thus the disjoint threshold lies between 11/32 and a constant strictly below 3/8. The residue pairing above gives a precise obstruction rather than treating all dense packets as interchangeable.
