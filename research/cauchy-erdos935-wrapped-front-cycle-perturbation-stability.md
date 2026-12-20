# The binary front-optimal cycle survives small smooth tail perturbations

[Riemann's exact binary front theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/bf6bd5d8b6214902622808d7d3b52293d5689f23) minimizes the mean of f(x)=4x³−3x+1 under T(x)=2x mod 1 at the two-cycle O={1/3,2/3}. The [wrapped cubic price](https://github.com/eliottcassidy2000/math/commit/e81d16b677ca96058aa52748199c69ac2085e63b) also has a right-tail term. The following gives a robustness test, not a claim that the actual full-strength right term passes it.

**Theorem.** For any bounded measurable Q on [0,1) that is C² in neighborhoods of both points of O, there exists ε₀>0 such that for |ε|<ε₀ the unique invariant probability minimizing the mean of f+εQ is the uniform measure on O. The minimum is exactly 1/6+ε[Q(1/3)+Q(2/3)]/2. The same lower bound holds for every initial phase's lower limiting Cesàro average.

## A two-step margin in the front certificate

Use g(x)=−x below 1/2 and g(x)=x/3−29/54 above, r=f+g∘T−g−1/6, and h(y)=max(0,−r(y/2)) on (2/5,1/2), zero otherwise. Put R=r+h∘T−h. Riemann's branch calculation gives R≥0. With d(x)=dist(x,O), it also gives

    R(x)+R(Tx) >= d(x)²/216.                  (1)

Here are bounds that make the positivity uniform. On an alternating branch r is the tangent remainder 4(x−c)²(x+2c), where c is the point of O in that branch. Away from the support of h no subtraction can decrease it. For y in the support of h, write y=2z. If the correction is active, r(y)−h(y)=r(2z)+r(z)>=1/216 by the cubic tangent bound in the cited proof. If it is inactive, the tangent remainder at y>=2/5 is at least 4(1/15)²(2/5+2/3)>1/216. The same bound holds at y=2/5. On the lowest branch, x<2/5 divided by two, r(x)=4x³−4x+5/6>=r(1/5)>1/216. For 1/5<=x<1/4, the next x lies in [2/5,1/2), so its remainder pays the required bound. On the highest branch, x>=3/4, r=f+(x−1)/3−1/6 is increasing and at 3/4 is 3/16. These cover all branches and prove (1).

## Match value and first derivative before comparing the perturbation

Let m be the two-cycle mean of Q. Choose a cubic Hermite polynomial H with H(2/3)−H(1/3)=m−Q(1/3) (e.g. H(1/3)=0). Choose the two endpoint derivatives so that

    2 H'(2/3)−H'(1/3)=−Q'(1/3),
    2 H'(1/3)−H'(2/3)=−Q'(2/3).

This system is invertible. Therefore U=Q+H∘T−H−m vanishes to order two at both orbit points. Locally Taylor bounds it by C d², and away from the two neighborhoods boundedness gives the same bound after increasing C. Since T is 2-Lipschitz on the circle and O is invariant, d(Tx)<=2d(x); circular distance to O here equals the written distance. Thus R+R∘T+ε(U+U∘T) >= (1/216−5|ε|C)d². In particular 5|ε|C<1/216 suffices. Averaging gives the claimed value; equality for an invariant measure implies support on O and invariance forces equal weights. For a finite orbit average the coboundary and the two-step overlap contribute only a bounded boundary error divided by the number of steps, so the same estimate bounds its lower limiting excess by a positive constant times its lower limiting mean squared distance from O.

## Archive crosswalk

- [Tournament zero-sum Lyapunov](https://github.com/eliottcassidy2000/math/blob/cc12c0547c135af801c828650c05f4976c835ac2/07-reflections/two-lyapunovs-the-tournament-game-and-the-e7-symplectic-tournament-kps.md) separates a certifying potential from an observed exponent; here the certificate is a two-step slack rather than convergence of individual phases.
- [Endpoint-retaining twisted cohomology](https://github.com/eliottcassidy2000/math/blob/047aa3575c2f9574fb41ecb5ec5965579e1ca7b6/01-canon/theorems/THM-3534-r5-middle-response-relative-cospan-and-twisted-h1-collapse.md) warns that a quotient can discard endpoint information. The repair here retains values *and derivatives* before replacing the potential by a coboundary; neither setting is an identification of the other's cohomology.
- [LRC covering state audit](https://github.com/eliottcassidy2000/math/blob/7a2296996ac5ff485080a4c48dd3117e89b52cae/03-artifacts/drafts/lrc14-proof-state-assessment-macmini-S59.md) keeps the interval case distinct from the global proof. Here the small-perturbation theorem is genuine but the size of the actual right-tail correction is a separate test.

Novelty: a quantitative two-step margin plus value-and-derivative calibration proves local stability of the front-minimizing cycle. No optimization of the full unscaled right-tail potential, exact finite-bank optimum, or statement on actual prime blocks.
