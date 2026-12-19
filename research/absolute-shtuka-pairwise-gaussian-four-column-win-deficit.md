# Four columns cannot keep the three-column half-win corner

The [sharp three-column quota triangle](./absolute-shtuka-gaussian-pair-data-sharp-three-column-quota-region.md) admits a named winner with quota 1/2 under pairwise independent Gaussian scores. With four or more columns that corner is impossible. A quantitative bound for each named quota is **13/27**. This is an upper bound, not a claim of sharpness at four columns. As before, this concerns what full pair laws encode, not the arithmetic source gluing.

It suffices to consider a distinguished column U and three rivals X_1,X_2,X_3. Apply the common Gaussian cdf; the four are now pairwise independent uniforms and comparisons are unchanged.

Condition on U=u. Let ℓ be the probability all three rivals are below u, r the probability all are above, and e the probability of a mixture. All rival marginals conditional on U=u are uniform, so ℓ≤u and r≤1−u. Write a=u−ℓ. The expected number of rivals below u is 3u. The all-below event contributes 3ℓ, and a mixed event contributes at least one. Hence e≤3a.

Let R be the span of the three rival scores. On the all-below event its conditional expected contribution is at most uℓ−ℓ²/3. Indeed the conditional probability that this event occurs and the minimum is less than t is at most 3t by a union bound. Integrating ℓ−3t for 0≤t≤ℓ/3 gives at least ℓ²/6 for the left-end loss. Applying the analogous bound at u gives at least ℓ²/6 for the right-end loss. The all-above contribution is bounded by (1−u)r−r²/3. The mixed contribution is at most e since R≤1. Since xL−L²/3 is increasing for 0≤L≤x, these bounds imply
```
E[R | U=u] ≤ (2/3)(u²+(1−u)²) + e.
```
Unconditionally, the sum of the three pairwise rival distances is exactly 2R. The rivals' pair marginals are independent uniform, so each distance has mean 1/3. Consequently E R=1/2. The displayed upper bound gives E e≥1/2−4/9=1/18. Finally,
```
P(U wins) = E ℓ = 1/2 − E a ≤ 1/2 − (E e)/3 ≤ 13/27.
```
A named quota with any further columns is at most its quota against a chosen three rivals, so the same bound holds. By contrast, with just two rivals the addition-mod-one construction attains 1/2. The new constraint uses expected span of the *rival* triangle, an observable fixed by their pair laws, together with the conditional all-same-side event at the distinguished column. A per-column Fréchet bound alone does not detect it.
