# The Berggren children recover their parent as three signed minors

Take primitive Euclidean parameters \(m>n>0\), coprime and of opposite parity. In a fixed parent chart write the three Berggren children as column vectors
\[
A=(2m-n,m),\qquad B=(2m+n,m),\qquad C=(m+2n,n).
\]
With the parent \(P=(m,n)\), these are four named vertices of the parent/children packet. Write \(p_{UV}=\det(U,V)\) for its directed comparison on any named pair.

The **three child-child comparisons recover the parent's actual primitive triangle**:
\[
p_{AB}=-2mn,\qquad p_{AC}=-(m^2+n^2),\qquad p_{BC}=-(m^2-n^2).
\]
In particular \(p_{AB}^2+p_{BC}^2=p_{AC}^2\). This is not a match of three unrelated numbers: the original Pythagorean triple is literally the three signed \(2\times2\) minors of its own next generation. The chart is unimodularly invariant, and the named signs specify how to recover \(m^2,n^2\) from the sum and difference of the two odd minors. At the root \((m,n)=(2,1)\), the **same parity** on the \(AC\) and \(BC\) edges hides the actual hypotenuse \(5\) versus odd leg \(3\). In general their difference in absolute value is \(2n^2\), so the first differing binary digit is exactly \(1+2v_2(n)\), counting the first bit as digit zero.

The two left child frames \(A,B\) agree on every opposite-parity parent as projective points mod two. More precisely, they agree mod \(2^k\) iff \(k\le v_2(2mn)\): two primitive columns over \(\mathbf Z/2^k\) determine the same projective point iff their determinant is zero there (one unit coordinate can normalize the other). The even Pythagorean leg is thus the **exact projective separation depth** of the two children. The third child \(C\) is distinct from both mod two. Boolean branching sees two addresses, but the integral chart sees three and records the missing separation in the even leg. No exchange of the two odd edges preserves the full integer data just because it preserves the mod-two stencil.

## The three marked parent edges complete the tetrahedron

Directly,
\[
p_{PA}=(m-n)^2,\qquad
p_{PB}=m^2-2mn-n^2,\qquad p_{PC}=-2n^2.
\]
These six edges obey the Plücker relation
\[
p_{PA}p_{BC}-p_{PB}p_{AC}+p_{PC}p_{AB}=0.
\]
Thus they are not six freely chosen edge weights. The child triangle carries the parent side lengths, while the opposite three edges encode which parent frame generated them; the tetrahedral constraint is an exact cancellation of its three matchings. Dropping to XOR keeps a comparison shadow but both the even leg and the difference of the odd legs can disappear. This gives a precise analogy with the [marked four-tournament XOR gate](https://github.com/eliottcassidy2000/math/blob/1f8974d364ec6b613dd4fe65cae2d104edcc4e3b/research/k4-hamilton-xor-and-rule90-sierpinski-overlap.md): retaining the integer marked read is what distinguishes pairs that entered the same Boolean bucket.

The [Petersen chart](https://github.com/eliottcassidy2000/math/blob/df98aab1f6a3de15b39a1ec52af3d384a18daeb6/research/petersen-five-tetrahedral-charts-odd-graph-three-five.md) supplies the finite label geometry: fixing the parent leaves exactly three edges of the opposite tetrahedron face. The Berggren recursion supplies the independent arithmetic construction. This dictionary matches the named incidences without claiming the infinite tree is the finite Moore graph, or that the minor identity decides which Fermat numbers are prime.
