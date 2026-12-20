# Exact feedback gap under a floor on every joint atom

Let R be fair and exactly n≥3 binary reports be available. Impose P(R=r,X=x)≥η for **every** full joint atom, and a separate floor ε on every singleton response probability conditional on either root. Write λ=1−2^(n+1)η. For 0≤η≤2^(-n-1) and 0≤ε≤1/2 the sharp excess accuracy of two adaptive reads over the best fixed pair is

    min(λ/4, 1/2−ε).

The formula makes no pair-TV assumption; a sufficient allowance to attain it is given below. A conditional-on-root full atom floor would be 2η, not η.

## Remove the uniform law

Subtract η from each atom. Unless λ=0 (the uniform case), the normalized remainder Q is still a probability law with a fair root. Every success probability, for every preassigned decision policy, is λ times its success under Q plus (1−λ)/2: a uniform independent root is guessed correctly exactly half the time. Thus separately optimizing adaptive and fixed policies scales their gap by λ. The singleton floor for Q is ε' = max(0,(ε−(1−λ)/2)/λ). The universal quarter cap and the [singleton contrast cap](https://github.com/eliottcassidy2000/math/blob/a0d8bb99bddf5a1a94b29ea440fb5b249ef44903/research/cauchy-broadcast-pair-tv-positive-floor-joint-envelope.md#high-floor-plateau) give λ min(1/4,1/2−ε'), equal to the displayed expression.

## Explicit attainment, also with controlled pair TV

Under Q use a fair starter independent of the root. On one starter outcome Y perfectly reports R and W has root correlation c; on the other swap these roles. Set c=min(0,1−4ε'), and use any additional reports as independent fair noise. Each payload has singleton correlation r=(1+c)/2. Perfect feedback reads the active payload. The fixed pair of the starter and a payload has score (3−c)/4; the pair of payloads has score (1+r)/2, no larger since c≤0. Added noise reports cannot improve either benchmark. Mixing Q with the uniform law as above attains the claimed bound simultaneously with both floors.

For this witness after mixing, the two starter/payload marginals spend joint TV λ(1−c)/4 each relative to their own matched star. Indeed their checkerboard strengths scale by λ: the starter stays fair under each root. The payload pair spends |λc−λ²r²|/2, because the conditional means are λrR and the conditional product mean is λc, equal under both roots. As c≤0, this is at most λ(r²−c)/2=λ(1−c)²/8≤λ(1−c)/4. All pairs involving added independent fair reports have zero TV. Hence the stated gap is attained even under a TV allowance δ≥λ(1−c)/4. This is a sufficient TV radius, not a claim about the smallest radius in general.

The distinction from a singleton-only floor is exact: whenever η>0, perfect accuracy is impossible even if adaptive selection can hide all singleton errors on unused branches. The uniform component alone forces error at least (1−λ)/2, which the construction attains.
