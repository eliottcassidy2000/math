# Overlapping rows improve the exponential gap fence

[Two integrations](https://github.com/eliottcassidy2000/math/blob/395d8ccc4ecaf7e26471f9626c485815569d59d1/research/gilbreath-minimum-sign-exponential-two-integration-gain.md) strengthen the strict full-rank minimum-sign bound, but their pointwise row-two floors cannot be attained simultaneously. Charging their necessary slack raises the leading coefficient from 48 to **53**. With P=2m+2 dyadic, the gap is at least

    53*2^m − 10m² − 32m − 48.

This is 6022 at width 16 and 1,733,926 at width 32. It is a strict frozen-sign obstruction, not a candidate prime realization.

Use the same half-gap array X and the uniform even-row floor from the [exponential fence](https://github.com/eliottcassidy2000/math/blob/dee6ab90de782b15e2d49809e3415338a4606d64/research/ramanujan-gilbreath-minimum-sign-exponential-gap-fence.md): B(2k)=3*2^k−2 and B(2k+1)=4*2^k−2. Write S_j=X₂(j)−B(j)≥0. The [sign transfer](https://github.com/eliottcassidy2000/math/blob/a7c502e0815792832aec914b82f02ecaded79c33/research/ramanujan-gilbreath-three-sign-packet-largest-gap-and-width-lift.md) gives an everywhere-positive third forward row too. Thus X₄(j)=|Δ²X₂(j)|. For j=2k the bare B second difference is 2^k, whereas X₄(2k)≥B(2k)=3*2^k−2. By the triangle inequality,

    S_(2k) + 2 S_(2k+1) + S_(2k+2) ≥ 2(2^k−1), 0≤k≤m−2.

Two integrations give X₀(P−1) a slack contribution Σ_j (P−2−j) S_j over the prior proof. Multiply each displayed inequality by λ_k=(P−3−2k)/2. At an odd site 2k+1 the charge 2λ_k equals its integration weight. At each even interior site 2k the combined charge λ_(k−1)+λ_k is also exactly its integration weight. The two even endpoints are charged less than their weights, so no slack is double counted.

In full-gap units the extra contribution is
     
    2 Σ_(k=0)^(m−2) (2m−1−2k)(2^k−1)
      = 5*2^m − 2m² − 4m − 4.

Add this to the previous 48*2^m−8m²−28m−44. The floor 272 from the arithmetic wheel remains sharper at width eight. There is no claimed optimality: the proof discards the directions of the signed fourth-row inequalities, including their mandatory aligned alternations. The construction is a weighted overlapping read bank in the spirit of [the interval-syndrome result](https://github.com/eliottcassidy2000/math/blob/c0a54c9143ab892ca6acc9dab6604249bfec17b5/research/gilbreath-two-color-handoff-sharp-interval-syndrome.md), but this time the weights charge genuine positive heights, not parity faults.
