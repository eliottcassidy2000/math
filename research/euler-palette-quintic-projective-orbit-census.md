# Quintic palette orbits have an exact arithmetic census

The [quartic scalar census](https://github.com/eliottcassidy2000/math/commit/b2e5a355158bce009f58a19036292bec0aa15bbd) uses a half-turn of the four conjugates. In degree five the corresponding Frobenius orbit is either entirely fixed projectively or moves in a packet of five. Over an odd prime field, put
\[
 f_p=\begin{cases}
  2,&p\equiv 1,-1\bmod5,\\
  1,&p=5,\\
  0,&p\equiv 2,-2\bmod5.
 \end{cases}
\]
Then the number of joint \(\mathrm{PGL}_2(\mathbb F_p)\)-and-Frobenius orbits of exact degree-five points is
\[
 \frac{p^2+1+4f_p}{5}.
\]
Exactly \(f_p\) of these types have all five conjugates in their one rational projective orbit; all others have just one conjugate in each rational orbit of a five-orbit packet. In particular the number of exceptional projective chart returns is not a constant independent of characteristic.

**Proof.** Let \(G=\mathrm{PGL}_2(\mathbb F_p)\), of order \(p(p^2-1)\). Its action on degree-five points is free, because the equation for a nonidentity projective map to fix a finite point has degree at most two. There are \(p^5-p\) degree-five points, hence \(p^2+1\) rational projective orbits. Frobenius has order dividing five on this orbit set. To count fixed orbits, count pairs \((x,T)\) with \(x\) of degree five and \(x^p=T x\). For every such \(x\), \(T\) is unique and has order five: iteration gives \(T^5x=x\), and \(T=1\) would give degree one. Divide the pair count by \(|G|\).

For each \(T\) of order five the equation \(x^p=T x\) has exactly \(p+1\) geometric projective solutions. In coordinates it is the homogeneous equation \(c X^{p+1}+dX^pY-aXY^p-bY^{p+1}=0\) for \(T(x)=(ax+b)/(cx+d)\); its two partials are \(cX^p-aY^p,\ dX^p-bY^p\) and have no simultaneous projective zero because the matrix is invertible. Iterating the equation shows every solution lies in \(\mathbb P^1(\mathbb F_{p^5})\). Its rational solutions are exactly the rational fixed points of \(T\); the rest have degree five.

If \(p\ne5\), such a \(T\) is semisimple. Its two eigenpoints are either rational (split) or exchanged by Frobenius (nonsplit), and the eigenvalue ratio has order five. Split is possible exactly for \(5\mid p-1\) and gives two rational fixed points; nonsplit is possible exactly for \(5\mid p+1\) and gives none. There are \(|G|/[2(p-1)]\) unordered rational eigenpoint pairs, and \(p(p-1)/2=|G|/[2(p+1)]\) nonsplit pairs. Each has a cyclic pointwise stabilizer of order respectively \(p-1\) or \(p+1\): rational coordinates send a split pair to zero and infinity, and for a nonsplit pair the eigenvalue ratio identifies the stabilizer with the norm-one group in \(\mathbb F_{p^2}\). Each such pair supplies four elements of order five. Multiplying by the number of solutions of degree five per element and dividing by \(|G|\) gives 2 in either admissible residue class. For \(p=5\) the elements are nontrivial unipotents, with one rational fixed point. At each of the \(p+1\) fixed points there are \(p-1\) such translations. So the fixed rational orbit count is \((p^2-1)p/|G|=1\). This proves \(f_p\), and cyclic Burnside gives the displayed formula.

A degree-five palette census distinguishes exact projective chart returns before pooling their rank counts. It concerns finite fields and this marked palette model, not quintic solvability, Fermat-prime exclusion, or prime adjacency.
