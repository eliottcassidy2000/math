# The nonlinear two-read TV envelope is sharp through radius 1/9

[Riemann's envelope](https://github.com/eliottcassidy2000/math/blob/01f8a06ee9edeee57cd1357e629d30a2327c9a5e/research/riemann-broadcast-two-read-shared-channel-tv-stability.md#stronger-nonlinear-envelope) bounds the adaptive advantage by 3/2−√(2−2δ) in a fair-root binary experiment whose root-labeled pair marginals are within TV δ of the star having the same single channels. Here is a witness attaining it for every 0≤δ≤1/9.

Put z=√(2−2δ), s=z/2 and t=2−z. In the comparison star use binary output-one probabilities (conditional on roots 0,1)

    A=(1−s,s), B=(0,t), C=(1−t,1).

Under root 1, C is constant. Modify the A,B table of the star by adding δ at (A,B)=(0,1),(1,0), and subtracting δ at (0,0),(1,1). Under root 0, B is constant; define the A,C table by reflecting the first-root construction (flip root and all outputs and interchange B,C). This specifies a genuine joint law because the remaining report is constant on each root slice. All individual channels are unchanged. Each modified root-labeled pair has TV δ (the modified 2×2 table lies on one root slice of weight 1/2). The B,C pair is unchanged. Feasibility is exactly the subtraction test δ≤min((1−s)(1−t),st). Over the stated range this follows from z≥4/3; the first subtraction constraint becomes equality at δ=1/9.

With A alone the success is s. On A=0, switching the decision only if B=1 gains ( (1−s)t+δ )/2=t/2−(2s−1)/2. The reflected switch uses C on A=1 and gains the same amount. If B is used on A=1 there is no gain: at B=1 the root is known, and at B=0 the root-1 likelihood is s(1−t)+δ=1−s, equal to the root-0 likelihood. The symmetric statement handles C on A=0. Thus AB and AC score s+((1−s)t+δ)/2, and BC scores (1+t)/2; they are equal since (1−s)t+δ=t−(2s−1). The adaptive gap is ((1−s)t+δ)/2=3/2−z. In particular the first-order coefficient relative to the independent-star optimum is exactly 1/√2. No claim is made for δ>1/9.

At the rational endpoint δ=1/9, (z,s,t)=(4/3,2/3,2/3). Conditional on root 1 the A,B probabilities in orders 00,01,10,11 are (0,1/3,1/3,1/3), and C=1. Reflect for root 0. This gives adaptive success 5/6 and best fixed 2/3. The other coordinates have one-sided zeroes; exact attainment here is not a full-support claim.
