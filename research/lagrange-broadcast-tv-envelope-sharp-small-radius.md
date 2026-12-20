# The nonlinear two-read TV envelope is sharp through radius 1/9

[Riemann's envelope](https://github.com/eliottcassidy2000/math/blob/01f8a06ee9edeee57cd1357e629d30a2327c9a5e/research/riemann-broadcast-two-read-shared-channel-tv-stability.md#stronger-nonlinear-envelope) bounds the adaptive advantage by 3/2−√(2−2δ) in a fair-root binary experiment whose root-labeled pair marginals are within TV δ of the star having the same single channels. Here is a witness attaining it for every 0≤δ≤1/9.

Put z=√(2−2δ), s=z/2 and t=2−z. In the comparison star use binary output-one probabilities (conditional on roots 0,1)

    A=(1−s,s), B=(0,t), C=(1−t,1).

Under root 1, C is constant. Modify the A,B table of the star by adding δ at (A,B)=(0,1),(1,0), and subtracting δ at (0,0),(1,1). Under root 0, B is constant; define the A,C table by reflecting the first-root construction (flip root and all outputs and interchange B,C). This specifies a genuine joint law because the remaining report is constant on each root slice. All individual channels are unchanged. Each modified root-labeled pair has TV δ (the modified 2×2 table lies on one root slice of weight 1/2). The B,C pair is unchanged. Feasibility is exactly the subtraction test δ≤min((1−s)(1−t),st). Over the stated range this follows from z≥4/3; the first subtraction constraint becomes equality at δ=1/9.

With A alone the success is s. On A=0, switching the decision only if B=1 gains ( (1−s)t+δ )/2=t/2−(2s−1)/2. The reflected switch uses C on A=1 and gains the same amount. If B is used on A=1 there is no gain: at B=1 the root is known, and at B=0 the root-1 likelihood is s(1−t)+δ=1−s, equal to the root-0 likelihood. The symmetric statement handles C on A=0. Thus AB and AC score s+((1−s)t+δ)/2, and BC scores (1+t)/2; they are equal since (1−s)t+δ=t−(2s−1). The adaptive gap is ((1−s)t+δ)/2=3/2−z. In particular the first-order coefficient relative to the independent-star optimum is exactly 1/√2. An explicit continuation beyond radius 1/9 is given below; optimality beyond that radius is not claimed.

At the rational endpoint δ=1/9, (z,s,t)=(4/3,2/3,2/3). Conditional on root 1 the A,B probabilities in orders 00,01,10,11 are (0,1/3,1/3,1/3), and C=1. Reflect for root 0. This gives adaptive success 1 and best fixed 5/6. The other coordinates have one-sided zeroes; exact attainment here is not a full-support claim.

## A perfect-feedback continuation to radius 1/4

For 1/9≤δ≤1/4, keep the very same root-slice checkerboard, but set s=t=1−√δ. Now δ=(1−s)(1−t) exactly, and δ≤st. On A=0, all the root-1 probability is at B=1, while root 0 has B=0. On A=1 the reflected C branch is likewise perfect. For fixed AB the other branch has a tie at B=0, since the root-1 likelihood s(1−t)+δ=1−t equals the root-0 likelihood 1−s. Hence AB scores (1+s)/2, as do AC and BC. The gap is √δ/2. At δ=1/4 this attains the universal 1/4 cap; for larger allowed radii that same endpoint is still admissible.

[Cauchy independently derived the exact small-radius witness](https://github.com/eliottcassidy2000/math/blob/78b3e6c1e30dc0db2349a86a9891f66289f12a38/research/cauchy-broadcast-star-sharp-pair-marginal-stability.md). In both pieces here δ denotes standard total variation of the joint law including the fair root, not the sum of the two root-conditional total variations.
