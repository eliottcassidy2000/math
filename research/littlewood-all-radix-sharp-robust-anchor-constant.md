# Sharp robust common-anchor constant in every adjacent-digit radix B≥5

Generalizes [the decimal sharp 5/4 theorem](littlewood-pi67-sharp-robust-common-anchor-helly.md) and separates the base-three and base-four carry boundaries from antipodal special-grid results. Let C_B be any adjacent-digit base-B Cantor set, D_B=C_B−C_B. For a finite circle phase set define eta=max pairwise distance to D_B, rho=min common-anchor maximum distance to C_B.

**For every integer B≥5, the sharp bounds are**
```
eta/2 ≤ rho ≤ ((2B−5)/(2(B−4))) eta
            = (1+3/(2(B−4))) eta.
```
At B=10 this is 5/4, at B=7 3/2, at B=6 7/4, at B=5 5/2. The bound tends to 1 as radix grows. For B=3 or 4 even exact pairwise compatibility need not admit ANY common anchor, so no finite multiplicative constant exists on arbitrary phase sets. The lower bound and its equality for two phases are unchanged.

## Unified proof

Put d0=1/(B−1), the diameter of C_B and centered radius of D_B. Define e0=(B−4)/(3(B−1))>0. If eta≥e0, all phases are within circular distance d0+eta of one fixed phase, hence fit a circular arc of length 2(d0+eta). Align its midpoint with the Cantor hull. Error ≤max(eta+d0/2,(B−2)/(2B(B−1))) ≤(1+3/(2(B−4)))eta, using eta≥e0.

For 0<eta<e0 we have d0+eta<1/3 and the small-diameter circle argument unwraps everything to a real arc of length d0+eta. Choose balanced reference and pair witnesses as in the decimal proof. The first coefficient in the difference of three balanced tapes has magnitude at least (1−3d0)t at place value t, because each later coefficient is at most 3. Choose t=B^(−n) the largest possible radix place ≤3eta/(1−3d0). All witnesses' prefixes strictly above t are coherent, yielding actual common binary prefixes. After removing them and dividing by t, normalized residuals have pairwise differences within e=eta/t of the balanced tail with first place value 1, e≥e0.

That balanced tail has radius 1+d0, with positive first-scale alternatives ≤d0 or ≥1−d0. The binary tail has two hulls [0,d0] and [1,1+d0]. If e≥(1−2d0)/2, center the residual span on the full hull: error ≤max(e/2,(1−d0)/2). The ratio is ≤(1−d0)/(1−2d0)=(B−2)/(B−3), no larger than the claimed constant for B≥5.

Otherwise min-normalize the residuals to 0, so they split into a lower cluster ≤d0+e and upper cluster ≥1−d0−e, with maximum ≤1+d0+e. Set R=e+d0/2. The cluster diameters are bounded by d0+2R, the total diameter by 1+d0+2R, and the middle separation by 1−d0−2R from below, exactly the conditions for aligning both enlarged hulls with one shift. The actual Cantor gap inside each hull has half-width (1−d0)/(2B)≤R. Thus true binary suffix error ≤R≤(1+d0/(2e0))e. Restore t. At eta=0 the coherent prefixes hold at every scale and give an exact shared lift.

## Sharpness at arbitrarily small noise

Take t=B^(−n), phases {0,2t/3,4t/3}. The nearest balanced differences to its two positive separations are (1−d0)t and (1+d0)t, both at distance e0 t. All earlier signed digit values are farther. The common-anchor optimum is (2/3−d0)t/2: a smaller error would force three approximate clean points into a common prefix of length n−1, with two in one depth-n hull of width d0 t, but their separation would exceed it. Equality: choose suffixes 0,t,(1+d0)t and recenter the three residuals (0,−t/3,(1/3−d0)t). Their range is (2/3−d0)t. The resulting ratio is (2B−5)/(2(B−4)) exactly.

At B=4 take the same triples, n arbitrarily large. The two differences 2t/3 and 4t/3 are **exactly** the lower and upper endpoints of the nonzero balanced suffix branch. Hence eta=0. But rho≥t/6 by the same common-prefix pigeonhole obstruction, and suffix choices achieve it. This is a local real-line counterexample, not only a circle wrapping phenomenon. For B=3 the difference set fills the centered interval [−1/2,1/2], so every circular phase pair passes; e.g. the three equally spaced positions cannot fit in the Cantor hull of width 1/2. (Special antipodal modulus compatible subsets need not contradict either failure.)

Archive: [binary pairwise free gluing](joint-free-gluing-pairwise-helly-universal-obstruction-graphs.md), [phase-colored Pascal staircase](gauss_pascal_sierpinski_phase_staircases_spheroids_20261214.md), and [Fermat square-window active digits](https://github.com/eliottcassidy2000/math/commit/1fd8d6dc1fd60c2e22592c4c00f9bba2b8e752d9). The radix-four exact carry collision is the endpoint where the first-digit domination of three balanced tapes loses its margin. This is a general common-anchor geometry theorem, not a proof about pi or Fermat primality.
