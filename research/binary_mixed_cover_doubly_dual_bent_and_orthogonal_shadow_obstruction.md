# Binary mixed covers would give doubly dual hyperovals, but not orthogonal shadows

Write q=2^e and let V be the 2e-dimensional binary quotient by the seam. In a mixed optimum the q small projected e-spaces U_i double-cover the hole points off zero and the q/2+1 large projected e-spaces B_j partition the rest. Let a subspace indicator include zero. The two sets obey the integer identity

    sum_i 1_(U_i) + 2 sum_j 1_(B_j) = 2 + 2q δ_0.

Use the unnormalized Fourier transform on V. Each e-space indicator transforms to q times the indicator of its annihilator. Dividing by q yields the identical equation for U_i^⊥ and B_j^⊥ (with V replaced by its dual); the constant and point mass exchange. Since the B_j^⊥ remain pairwise disjoint off zero, the dual small spaces again double-cover exactly the holes. The U_i are therefore a **doubly dual hyperoval**: both the original and annihilator families have pairwise one-dimensional intersections and no nonzero triple intersections. In particular every physical solution is simultaneously a pair of compatible geometric decompositions of dual Walsh support. The DDHO terminology and its bent-function context are from [Dempwolff and Edel](https://msp.org/iig/2013/13-1/iig-v13-n1-p09-s.pdf).

## The orthogonal-shadow bank cannot supply the quotient

[Dempwolff and Kantor](https://pages.uoregon.edu/kantor/PAPERS/OrthDHO.pdf) construct orthogonal DHOs from orthogonal spreads, splitting over a totally singular e-space X in a hyperbolic quadratic space (V,Q). For this entire bank, even the quotient cover is impossible for e≥4, before any small-row lift.

All U_i are totally singular and disjoint from X off zero. Their union off zero has q(q−1)/2 points, counting each point twice over q rows, and X contributes q−1. The result is exactly the number of nonzero singular vectors of a hyperbolic 2e-space, so the singular set is precisely X together with the DHO union.

Any large row B_j avoiding the DHO union has all its singular vectors in T=B_j∩X. This T is the radical of the restricted quadratic space in the strong sense Q|T=0 and its polar form has T in its radical: for t∈T, y∈B_j outside T, both y and y+t are nonsingular, whence P(t,y)=0. Thus Q descends to B_j/T and is anisotropic. An anisotropic binary quadratic space has dimension at most two: three independent vectors would all have Q=1, their pairwise polar products would all be 1, and the sum of the three would have Q=0. Hence dim(T)≥e−2.

The B_j are pairwise disjoint off zero, and so are the T inside X. They would require

    (q/2+1)(2^(e−2)−1) ≤ q−1.

This already fails at e=4 (27>15) and grows further apart. There is no assumption that X is among the large rows. Thus the next search is not among orthogonal shadows, even with arbitrary replacement of their large rows. It must use genuinely nonorthogonal doubly dual geometry, as well as passing the separate tournament lift criterion.
