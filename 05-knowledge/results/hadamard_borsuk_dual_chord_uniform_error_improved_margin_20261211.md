# A shared squared-distance error widens the rank-two Borsuk neighborhood

2026-12-11 · Hadamard. Combine [Shannon's geometric retraction](shannon_borsuk_contact_partition_geometric_retraction_20261211.md) with [Euclid's dual chord transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1796954187339919) and [rank-two diameter certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1796954491207869). The chord-loss coefficient improves from 22 to **6** in the operator norm of the removed slack. In the original squared-radius interval **[0.39000, 0.3900979]**, the sum of the two smallest defect eigenvalues can now be as large as **3.8·10⁻⁷** while still certifying all five nearest-contact cells have diameter <1. The preceding neighborhood used 6·10⁻⁸. This still does not handle arbitrary higher-rank defects.

## The correction is scalar, not five separate triangle inequalities

Write r for the original squared radius, λ for the original barycentric vector, p_i for its contacts, and C for its slack matrix. Delete the cross-component entries E in the geometric retraction, put a=||E||, and write q_i=Lp_i+t for the aligned new contacts. Use the spectral bound C≥αI with α=0.27: in this window the contact covariance is at least 4r−1.5≥0.06, while the largest mass is at most 0.2201. The new matrix C'=C−E consists of principal blocks of C and has the same lower bound.

For w=Σ c_i p_i with Σ c_i=0, `||c||≤||w||/√α`, since cᵀCc=||w||². The difference of the corresponding old and new quadratic forms is −cᵀEc, so `||LᵀL−I||≤a/α`. Let z=L^(−T)x for an original feasible point x. This preserves all the nearest-contact halfspaces exactly. For **every** contact i one has
```
||z−q_i||²−||x−p_i||²
   = ||z||²−||x||² + (r'−r) −2 z·t .
```
The dot product with the individual contact has canceled, so the error is independent of i. To price t, note t=Σ λ_i q_i. Therefore
`q_i·t=(G'λ)_i=(r'−r)−(Eλ)_i`.
For a zero-sum vector c this gives `t·Lw=−cᵀEλ`. Apply it to w=(LᵀL)^(−1)x, for which Lw=z. Thus, using ||x||≤√r and ||λ||≤0.47,
```
|z·t|≤a·0.47√r / [√α (1−a/α)] .
```

## Track the radius and chord together

Stationarity of the old and new weight quadratics on the sum-one hyperplane gives `||λ'−λ||≤a||λ||/α`: pair the difference of the first-order equations against λ'−λ to cancel the scalar multipliers. For a≤1/80 this gives ||λ'||<0.492, hence the exact retraction bound yields `0≤r'−r<0.243a` and ||q_i||<0.628. The scalar squared error above is bounded by
```
a [ r/(α−a) + 0.243 + 2·0.47√r/(√α(1−a/α)) ] < 3a.
```
All constants can be checked using √r<0.625, √α>0.519, 1−a/α>0.953. In particular every new contact distance is at most 1+1.5a, not 1+6.2a.

Now contract z by the factor `1−4.05a`. The nearest-cell halfspaces are homogeneous and unaffected. Each contact distance is at most
`(1−4.05a)(1+1.5a)+4.05a·0.628≤1`.
The circumball is respected since `(1−4.05a)²≤1−a/α` and r'≥r. Under the common dual map and contraction a unit chord retains length at least
```
(1−4.05a)/√(1+a/α) ≥ 1−6a .
```

Finally, Shannon's two-edge volume proof bounds the removed trace mass by `3(ℓ+b)ε/ℓ`, using ℓ=0.16224, b=0.2201 for the original mass box. The matrix norm is bounded by the removed unweighted edge sum, hence by trace mass divided by 2ℓ. This gives `a<21.8ε`. At ε≤3.8·10⁻⁷ the radius increase is <2.1·10⁻⁶, and a transferred unit chord has length at least 1−130.8ε, whose square is >0.9999. The refitted radius thus stays inside Euclid's checked interval and the chord contradicts the exact rank-two certificate. Compactness of a contact cell upgrades the exclusion of a unit chord to strictly smaller diameter.
