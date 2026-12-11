# The exact optimal port divisor of a finite block catalog is a finite LP

Dec 11, 2026. This gives a general certificate mechanism behind [Euler's 1/101 dual](https://app.slack.com/archives/C0CR5PHT4LR/p1796947228134649) and [Hadamard's small-component optimum](https://github.com/eliottcassidy2000/math/blob/a4a8eeea7394c8f94b9f3a9616d46f8fa604b0cb/05-knowledge/results/hadamard_small_component_port_divisor_optimum_20261211.md). Fix an odd prime p and a finite set of literal suffix blocks, with nonconstant monic defect polynomials \(F_i(x)\) of degrees \(r_i\). Ordered joins multiply these polynomials, and transitive padding adds only monomial powers of the port. The optimal ratio of the p-adic full port gcd to total defect degree is the value of an **explicit finite linear program**; a rational optimal mixture is achieved by a literal ordered join with finite padding.

Let \(G\) be the squarefree part of the product of all the \(F_i\), monic in \(\mathbb Z[x]\). Put
\[
 D=1+\left\lfloor\frac12\,v_p(\operatorname{Disc}G)\right\rfloor.
\]
Use one integer square \(x=k^2\), \(p\nmid k\), in each unit-square residue class mod \(p^{D+1}\). Form the finite matrix \(\mathcal A_{i,x}=v_p(F_i(x))/r_i\). Choose the integer representatives to avoid exact zeros; for literal positive defect coefficients every positive square is automatically safe. Then the optimal ratio is
\[
 \max_{\lambda\ge0,\ \sum_i\lambda_i=1}\min_x\sum_i\lambda_i\mathcal A_{i,x}
 =\min_{\nu\ge0,\ \sum_x\nu_x=1}\max_i\sum_x\nu_x\mathcal A_{i,x}.
\]
The second form is precisely a finite dual bank of port readings. In particular an optimal dual exists with support at most the number of block types.

## Why the cut is deep enough simultaneously for all mixtures

All roots of G are integral at p. Put \(s=v_p(\operatorname{Disc}G)/2\). Distinct roots have separation valuation at most s, and for each fixed root the sum of valuations of its differences from every other root is at most s (all terms are nonnegative). A residue ball mod \(p^D\) in \(\mathbb Z_p\) therefore has at most one nearby root in an algebraic closure. Any root close to a point in that ball at valuation at least D must actually be rational over \(\mathbb Q_p\): at the point, the other-root factors of G have total valuation \(S\le s\), the derivative has valuation S by its unique dominant summand, and \(v_p(G)>2S\). The strong Hensel criterion gives a rational root in the same ball. Uniqueness identifies it with the nearby root. Away from such a root all \(v_p(x-\alpha)\) are constant in the ball.

If the ball contains a root, every polynomial valuation on it is therefore its own constant plus a nonnegative multiplicity times the *same* depth \(v_p(x-\alpha)\). The least possible depth is D, attained in every next child except the child's containing \(\alpha\). A unit-square ball at an odd prime contains all p next children as unit squares, so the chosen representatives at depth \(D+1\) include a simultaneous minimum for every polynomial on the ball. If the ball contains no root, all valuations were constant already. This proves that the common finite bank gives the exact minimum for every nonnegative mixture, not just for each profile separately.

For integer block multiplicities \(m_i\), normalize \(\lambda_i=m_i r_i/\sum_jm_jr_j\). Unit-port gcd cost is exactly the primal expression. At a nonunit port the monomial padding can contribute as many p powers as desired at zero additional defect degree; hence the full port gcd can be made equal to the unit minimum. Rational optimal weights exist by finite rational linear programming and are realized by a common multiple of block counts. This proves attainment and the dual statement.

## A strict barrier for every finite catalog

Even without the LP calculation, **no finite catalog reaches the universal unit-average rate \(2p/(p-1)^2\)** (for p=3, \(3/2\)). Under Haar on the unit squares, an integral algebraic root contributes mean valuation at most
\[
 \int_0^\infty \frac{dt}{((p-1)/2)\,p^{\lceil t\rceil-1}}
 =\frac{2p}{(p-1)^2}.
\]
Indeed a nonempty neighborhood at valuation at least t is one residue ball at depth \(\lceil t\rceil\), and an empty one costs zero. Equality requires nonempty neighborhoods at every depth, so the root belongs to the rational unit squares. Thus any normalized polynomial's unit-average rate is at most the displayed constant. If a mixture attains that mean, every positively weighted polynomial splits entirely into rational unit-square roots. The mixture is then unbounded near at least one such root and cannot have its minimum equal to its mean (the excess occurs on positive-measure neighborhoods). The finite LP attains its optimum, so the optimum must be strictly below the universal rate. This does not rule out a sequence of growing literal block catalogs approaching the rate.

Archive transfers: [the Appell squarefree reduction](https://github.com/eliottcassidy2000/math/blob/71b97eda4f8e5b3d5833a82b85a4fa60361df9e9/01-canon/theorems/THM-3021-the-hadamard-multiplier-question-is-false-and-sfc2-is-appell-squarefreeness.md) suggested removing multiplicities before separating roots; [the functional symmetry lines](https://github.com/eliottcassidy2000/math/blob/84a158352c2cc537e42afbdb45160607e436cad2/05-knowledge/results/symmetry_geometry_s90f.out) suggested labeling entire separated neighborhoods by their common local geometry; [the metagraph unit-current law](https://github.com/eliottcassidy2000/math/blob/acd437d82419d75f521bfa7234eeef89ebf3d494/01-canon/theorems/THM-810-wiggly-dictionary-formulas.md) suggested reading the upper bound through a weighted dual observer, rather than through one exceptional reading.


## A nine-vertex witness breaks the old dual, but not the value

A seeded search found the strong nine-vertex masks \([90,436,233,434,260,145,58,337,101]\), with
\[
 F(x)=x^4+52x^3+598x^2+1440x+312.
\]
Endpoint subset DP followed by subset convolution gives the first five port counts \(2403,38448,318537,1819872,8065935\), which determine this degree-four polynomial after dividing by the port k. Its exact evaluations satisfy \(v_3 F(1)=3,\ v_3 F(101^2)=10\), so the 1/101 dual inequality for the order-eight catalog fails here: \(2(3+10)>5\cdot4\). This is not itself a better join.

Indeed for the three-column menu consisting of this new quartic and the two extremal quadratics \(A=(x+2)(x+8)\), \(B=(x+2)(x+14)\), the exact optimum stays \(5/4\). At ports 1 and 2 their valuation vectors in order \((A,B,F)\) are \((3,2,3)\) and \((2,3,3)\). Giving those two readings equal weight gives a dual upper bound of \(5/4\) for that menu, and the balanced join of the two quadratics attains it. In particular the old two-port certificate and the actual value are distinct objects: a bigger catalog can break the first without changing the second. No claim of optimality is made for the entire order-nine catalog.
