# A square and a triangle of locked Frobenius phases have an extra joint floor

For the abstract independent-field phase model, take a regular square of four phases
`cos U, -cos U, sin U, -sin U` and a regular triangle of three phases `cos(V+2jπ/3)`, with U,V independent uniform. Let R denote half the range of the combined options. The two isolated floors are √2/2 and 3/4, but the **joint floor is (√6+3√2)/8**, about 0.8365, strictly greater than either. Also, with c=(√3−1)/2,
 
    P(R ≤ (√6+3√2)/8 + ε) ~ 96 ε² / (π² c (1−c)²).

Adding k independent opposite-sign pairs and ℓ independent singleton fields multiplies this coefficient by 2^(−k)(2/3)^ℓ, leaving the floor and exponent unchanged.

This is an abstract clock model, not a claim that both locked blocks occur in one split Paley fiber. In particular the [full rational two-torsion restriction](https://github.com/eliottcassidy2000/abstract-structures/blob/7c81b4ad7a5b0cb7cc4843238caa3971a57884c0/abstract-concepts/paley-full-two-torsion-one-harmonic-frobenius-decoder.md) forbids these non-sign phase sets for those split curves.

## Floor

The square always fills an interval [−M,M], where M=max(|cos U|,|sin U|). Its least possible M is m=1/√2, attained at four angles. By rotation and overall reflection of the triangle's values, reduce its extreme magnitudes to A=cos θ and B=cos(π/3−θ), with 0≤θ≤π/6. The larger one A always exceeds m. Minimize A+max(B,m): before B=m this decreases; afterwards A+B=√3 cos(θ−π/6) increases. The unique reduced minimizer is θ0=π/12, so the least half-range is (cos(π/12)+m)/2. The isolated triangle floor 3/4 follows by minimizing A+B over the same reduced range, and the isolated square floor is m. The shape obstruction is that a triangle at its own minimum occupies [−1/2,1] up to reflection, which cannot fit a square at its minimum.

## Exact onset

Near one minimum, use U displacement x and triangle displacement t from θ0. Set s=sin(π/12) and c=s/m. Then M=m+m|x|+O(x²), A=cos(π/12)−st+O(t²), B=m+mt+O(t²). Consequently twice the excess is

    m (max(|x|, t) − c t) + O(x²+t²).

The bracket is positive away from the origin and grows linearly in distance, so the event is localized at scale ε. The limiting region with bracket ≤L, L=2ε/m, has −L/c≤t≤L/(1−c) and |x|≤L+ct. Its area is L²/[c(1−c)²]. There are four square minima and twelve triangle minima on [0,2π)², and uniform density 1/(4π²). This gives the coefficient. The extra independent options must land in the limiting minimizing interval or its reflection. An opposite-sign pair fits with probability P(|cos U|≤m)=1/2. The singleton probability is (arcsin(m)+arcsin(cos(π/12)))/π=2/3. Boundary sets have zero measure, so continuity and the rescaled local integration give the stated multiplicative factors.

This combines [Euler's phase-block separation](https://github.com/eliottcassidy2000/math/blob/e6f1f1547da257f5a61eecc7503b7fd90d4dbd95/research/euler-paley-frobenius-phase-locked-blocks.md), the [two-block anchored floor](https://github.com/eliottcassidy2000/math/blob/0e9bf6032e3d0b8ec2ce6fb97eaabcf11ad506fb/research/euler-paley-locked-pair-with-sign-anchor-radius-floor.md), and [Shannon's local onset cone](https://github.com/eliottcassidy2000/math/blob/f940f46ccba8cacdba50eadc83592729b5e49016/research/shannon-paley-locked-pair-positive-floor-onset-and-crossover.md). Here the triangle and square compete through their **asymmetric interval requirements**, not through their individual radii.
