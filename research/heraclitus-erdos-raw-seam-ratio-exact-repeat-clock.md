# The runner-up ratio has an exact repeat clock

Follow the [joint ellipse proof](https://github.com/eliottcassidy2000/math/blob/3152b7eca1cf28dce5bee809a4fae4a4758aa790/research/heraclitus-erdos-raw-seam-minimum-runner-up-joint-ellipse.md), using the [exact distinction between the smallest and runner-up magnitudes](https://github.com/eliottcassidy2000/math/blob/1eb4912c3572c9ab59129eaca59a8f3d02322666/research/erdos-omission-raw-gap-exact-runner-up.md). In the reference omission seam, let aₙ,bₙ be those magnitudes at n=L−2, n≥15, and R=bₙ/aₙ's limit.

**Exact sign word.** Mark whether bₙ/aₙ−R and bₙ₊₁/aₙ₊₁−R have the same sign. The marked edges form a mechanical binary word: for fixed real u,
```
mark(n)=floor(u+(n+1)s)−floor(u+ns),     s=(π−arg α)/π,
```
where α is the upper-half-plane root of x³−4x−16. Thus consecutive marked edges are separated by exactly 3 or 4 positions, and both distances occur infinitely often. Every block of J edges has a mark count within 1 of Js, uniformly in the depth. Runs of repeated signs never reach 3 consecutive signs. The longest alternating run has exactly four signs.

**Derivation.** The exact subtraction bₙ−R aₙ is 2 Re(H αⁿ) with H=C(α)(R(α)−R(λ))≠0, in the notation of the joint-ellipse proof. Since aₙ>0, the ratio has the same deviation sign. Set β=π−arg α, γ=arg H and u=(π/2−γ)/π. The sign equals (−1)^n times the sign of sin(π(u+ns)), with s=β/π. There are no zero values for n≥15: the rational bₙ/aₙ cannot equal R=(20−5λ+36/λ)/16, for otherwise λ would satisfy a quadratic over Q, contrary to irreducibility of its cubic. A sign repeats exactly when floor(u+ns) jumps, proving the formula.

For λ∈(3,31/10), tan² β=64/λ³−1 lies strictly between 1 and 3. Hence 1/4<s<1/3. The earlier nonroot-of-unity argument makes s irrational. The first index of every successive jump is determined by crossing the next integer in u+ns, so spacings are floor(1/s)=3 or ceil(1/s)=4. Both occur infinitely often by irrationality and the bound on cumulative mark counts. An alternating run from immediately after one marked edge to immediately before the next has length equal to their spacing, so the exact largest alternating run has length **four**. Adjacent marked edges are impossible, and one marked edge gives two equal consecutive signs, proving the other sharp run bound.

This clock keeps the chronological structure lost by the one-depth arcsine law. It applies only to the raw-gap reference model, not to minima or extremizers of the unrestricted Erdős problems.
