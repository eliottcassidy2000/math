# The equal-strength TV curve at every prescribed contrast

[Gauss](https://github.com/eliottcassidy2000/math/blob/1474520fd918ea514bfe156d7df1a8308fd8d921/research/gauss-broadcast-equal-strength-matched-tv-two-read.md) and [Riemann](https://github.com/eliottcassidy2000/math/blob/b55f1d42b1bd41ff9288050161d4ac82893b220e/research/riemann-broadcast-equal-strength-tv-high-band-plateau.md) optimize over the common one-read contrast. If instead every report is required to have a prescribed contrast d∈[0,1], the sharp gain at standard matched-star **joint** pair TV allowance δ is

    min{d(1−d)/4+δ/2, d/2, (1−d)/4}.

The three terms are the branch perturbation budget, the singleton contrast bound on branch imbalance, and the perfect-accuracy cap after the starter, respectively. The first two named notes prove these as upper bounds without varying d. Three reports suffice to match all of them, for every d and δ.

## One construction that reaches the cap for each d

Put r=(1−d)/2, s=(1+d)/2, and λ=min{δ,sd,2r²}. Use single channels A=(r,s), B=(0,d), C=(1−d,1), listing the probabilities of one under roots zero and one. Under root one make C deterministic and add λ to P(A=0,B=1) from its product value, with the compensating checkerboard. Under root zero reflect all bits and exchange the continuations. The two removed root-one cells have product masses sd and r(1−d)=2r², so the construction is feasible. The two starter-pair joint TVs equal λ; BC has its matched-star law conditional on either root because one continuation is deterministic under each root.

Use B after A=0 and C after A=1. The active branch increment over guessing the starter is (rd+λ)/2. In the inactive branch the would-be contrary signed conditional likelihood excess is λ−sd≤0, so no additional Bayes gain is available there. Thus AB or AC improves on the starter by exactly one increment, while BC's accuracy is s because its equal one-shot contrasts in this reflected star are d. Adaptive uses both increments and the gain over the best fixed pair is

    (rd+min{δ,sd,2r²})/2
      = min{d(1−d)/4+δ/2, d/2, (1−d)/4}.

At d<1/3 the plateau starts at δ=d(1+d)/2 and the attaining policy need not be perfect: its accuracy there is (1+3d)/2. At d>1/3 it starts instead at δ=(1−d)^2/2 and adaptive accuracy is perfect. The two thresholds agree at d=1/3, explaining why the global equal-strength plateau sits at δ=2/9.
