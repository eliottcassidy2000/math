# Seven quintic charts: one spread and six directed norm patterns

[Euler's trace-zero plane model](https://app.slack.com/archives/C0CR5PHT4LR/p1796880216395369) realizes the seven unordered-mark quintic classes as the seven \(C_5\)-orbits on binary planes in \(V=\ker(\operatorname{Tr}_{32/2})\). There is a canonical way to distinguish them without enumerating 35 planes:

* One orbit consists of the five \(\mathbb F_4\)-lines in a hidden \(\mathbb F_{16}\) model of \(V\). They form the unique \(C_5\)-invariant spread in this plane list and are all singular.
* Each of the other six orbits is a directed arrow \(\lambda\to\mu\) between two distinct norm colors in \(\mathbb F_4^\times\). The plane has **two** nonzero points of color \(\lambda\) and **one** of color \(\mu\).
* Exactly the two arrows pointing to one distinguished color are singular. The four remaining arrows are smooth.

Thus the three singular classes are one spread plus two incoming arrows. The six directed comparisons and the seventh class come from relative norms, not just matching counts.

## The intrinsic \(\mathbb F_4\) axis

Squaring on \(V\) has order five and is irreducible over \(\mathbb F_2\), since the nontrivial factor of \(X^5-1\) is irreducible of degree four. Its commutant is \(\mathbb F_{16}\), so we may identify \(V\) with \(\mathbb F_{16}\) as a binary vector space and squaring on the old chart with multiplication by a primitive fifth root in the new chart. The embedded \(\mathbb F_4\) is intrinsic; choosing a generating vector for this one-dimensional module only renames norm colors by a common factor. Write \(N(z)=z^5\in\mathbb F_4\) for the relative norm. The three nonzero point orbits are its three nonzero fibers.

The invariant alternating form \(B\) (the earlier trace pairing) becomes
\[
 B(x,y)=\operatorname{Tr}_{16/2}(\gamma x y^4),
 \qquad \gamma\in\mathbb F_4^\times.
\]
Indeed the ordinary field trace expresses it as \(\operatorname{Tr}(xL(y))\) for a binary-linear map \(L\). Invariance under a primitive fifth root \(\zeta\) says \(L(\zeta y)=\zeta^{-1}L(y)\). The map \(y\mapsto y^4\) is one such intertwiner; comparing with it gives a scalar in the commutant. Symmetry of \(B\) then gives \(\gamma^4=\gamma\). For every \(z\ne0\), the plane \(z\mathbb F_4\) is isotropic since products \(x y^4\) from that line lie in \(\mathbb F_4\), whose relative trace from \(\mathbb F_{16}\) is zero. Its three nonzero points have all three distinct norm colors. The five such planes partition the 15 nonzero vectors, and the fifth-root action is transitive on them.

## Exact arrow classification

For any binary plane with nonzero members \(x,y,x+y\), write \(t=y/x\) and divide its three norm readings by \(N(x)\). This gives
\[
1,\quad N(t),\quad N(1+t),
\qquad
1+N(t)+N(1+t)=t+t^4.
\]
If all three colors are distinct, their sum is zero, forcing \(t\in\mathbb F_4\), the spread case. They cannot all coincide: then \(t\) has relative trace and norm both 1, so solves \(T^2+T+1=0\) and is again in \(\mathbb F_4\), a contradiction to the all-equal pattern. Thus every remaining plane has exactly two repeated colors.

For repeated color \(\lambda\) and singleton color \(\mu\ne\lambda\), choose \(x,y\) to be the repeated pair. There are five choices of \(x\) and exactly two choices of \(t=y/x\): \(t\in\mu_5\setminus\{1\}\) and
\[
 N(1+t)=t+t^{-1}=\mu/\lambda.
\]
The four nontrivial fifth roots give the two nonidentity elements of \(\mathbb F_4^\times\), each twice, by reciprocal pairing. Divide the ten ordered choices by two to get five planes in this arrow, exactly one fifth-root orbit. Since all five planes in a repeated-color orbit cannot be disjoint (they use two points of a given color each), the spread orbit is indeed the only spread among the invariant plane orbits.

Finally, on these planes
\[
B(x,y)=\operatorname{Tr}_{4/2}\!\left(\gamma N(x)(t+t^{-1})\right)
      =\operatorname{Tr}_{4/2}(\gamma\mu).
\]
The only nonzero trace-zero element in \(\mathbb F_4\) is 1. So isotropy is precisely \(\mu=\gamma^{-1}\), the promised marked target. Changing the identification of \(V\) with \(\mathbb F_{16}\) rescales all norm colors and this target together.

## The exceptional numerical ambiguity has a simple intrinsic diagnosis

In Euler's original binary encoding for \(\alpha^5+\alpha^2+1\), the three point orbits have least representatives \(2,6,9\); the spread plane with nonzero vectors \(\{2,29,31\}\) meets each once. Its duad spectra from the two ratios in the plane construction are the quintic orbits with least labels \(6,9\). The nonisotropic plane \(\{6,9,15\}\) has the same pair of quintic orbits, but a repeated norm color. The pair \(6,9\) lies in one of the [alternating triangles](https://github.com/eliottcassidy2000/math/commit/dc570bdd50cb60b0b358ec3f3097eec38241f39b). Thus in that fiber forgetting incidence can't distinguish the spread's one-of-each pattern from a genuine arrow. The relative norm profile is a small exact mark that does distinguish them.
