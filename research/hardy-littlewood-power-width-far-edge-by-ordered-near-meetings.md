# Ordered near-meetings give a far-edge twin test at any power width

The [moving-clock two-pool reduction](https://github.com/eliottcassidy2000/math/blob/c7cab9e58907e9ec7e16a10e04be14e1c85c22ce/research/hardy-littlewood-stretched-exponential-far-band-two-moving-pools.md) makes the signed endpoints meet exactly. The [irrational-delay argument](https://github.com/eliottcassidy2000/math/blob/c02edcd1f59b913d1ed16c06d11a25815079ed8f/research/hardy-littlewood-far-edge-complete-delay-dichotomy.md) instead uses *ordered* nearby endpoints. Combining the geometric waiting mass with the second idea narrows the arithmetic hypothesis much further: **one positive pool of two rectangles, using only separations h>X−O(X^ρ), suffices at any fixed 0<ρ<1.** No commensurability or switching schedule of cutoffs is required. The relative error need only be o(1). The new arithmetic estimate, on those sparse rectangles, is not proved here.

## Exact power-width target

Let t=log X, λ(t)=exp(−(1−ρ)t), S(t)=t−λ(t), R(t)=ρt, and V(X)=2C₂∫₂ˣ du/log²u. Use the same late interval (exp S(t),X] and early prefixes (0,X^ρ] and (0,X^(ρ²)]. Require
```
(1/2) Σ_(i=1,2) {
 A(X^(ρ^i)) [A(X)−A(exp S(t))]
 / [V(X^(ρ^i)) (V(X)−V(exp S(t)))]
} = 1+η(t),   η(t)→0.
```
Every constituent separation is strictly above X−2X^ρ for large X, since the late width is at most Xλ(t)=X^ρ and the early start is at most X^ρ. These are ordered pairs of twin starts, i.e. a weighted four-prime aggregate. The usual upper-sieve bound A(X)≪V(X) is the only other prime input. This is a sufficient route, not a converse from a qualitative twin asymptotic (a qualitative asymptotic does not control the late interval of length X^ρ).

## Signed waiting paths in physical log time

Write a(t)=A(e^t)/V(e^t), b(t)=V(exp S(t))/V(e^t). The exact recurrence is
```
a(t)=b(t)a(S(t))+(1−b(t))(1+η(t))/[(a(ρt)+a(ρ²t))/2].
```
Here 1−b(t)≍λ(t). The upper sieve bound and η=o(1) make the second term at least c(1−b(t)); iterating the first term until t has decreased by one gives a uniform positive floor for a(t), since the b products telescope and their final product is bounded below one. Thus f=log a is bounded. Taking logarithms by the weighted-gradient identity on this compact range yields
```
f(t)=w(t)f(S(t))−p(t)f(ρt)−q(t)f(ρ²t)+O(λ(t)|η(t)|),
w+p+q=1,   p,q≍λ(t),   w=1−Θ(λ(t)).
```
Also f(t₁)≤f(t₂)+C(t₂−t₁) for large t₁≤t₂: log A is nondecreasing and (log V(e^t))' is bounded. We will use this one-sided inequality in its specified order, not assume a modulus for upward jumps.

Unroll the positive S steps until the physical log wait d=t−S^j(t) first reaches one. Each wait mesh step is exactly λ(S^j(t)) and the product of w along up to one unit of wait stays bounded below, since Σλ is the elapsed physical log time. Thus for any fixed subinterval I⊂[0,1] of positive length, the total mass of p-jump leaves (or q-jump leaves) whose wait d is in I is at least c|I| for sufficiently large initial time. This follows by summing the mesh steps in I, with endpoint loss going to zero. The same bound holds uniformly if I varies within [0,1] but has a fixed positive length. No ratio between the meshes near t and near ρt is needed.

Keep the direct negative q-jump leaves; expand each negative p-jump leaf through another such positive wait and keep its p-jump leaves, which now have positive sign. The total unsigned leaf coefficients before pairing are at most one. The direct negative leaves land at ρ²t−ρ²d. The positive double-jump leaves land at ρ²t−ρ²d₁−ρd₂. On any fixed interval I⊂[ρ²/4,ρ²/2] of offset from ρ²t, the direct negative mass is at least c_ρ|I|. For the double jump restrict d₁∈[0,1/8], which contributes fixed positive mass. For each such d₁, the condition ρ²d₁+ρd₂∈I gives an interval for d₂ within [0,1] of length |I|/ρ, so the positive mass is at least c_ρ'|I|. The lower constants are independent of I; for each finite set of intervals take t sufficiently large.

## Pair in ordered subintervals, not at equal clock addresses

Partition [ρ²/4,ρ²/2] into equal bins of width at most ζ. To bound f from above, in each bin pair positive mass in the higher-offset half with negative mass in the lower-offset half. The positive leaf is at the earlier time; its value minus the negative leaf’s value is at most Cζ by monotonicity. For a lower bound reverse the halves. Each bin gives pairable mass at least c_ρ times its width, so the total paired mass is bounded below by a positive constant independent of ζ. The unpaired leaves have unsigned mass at most 1−c_ρ''. Errors are O(sup|η|) on the backward range: every expansion path spends at most two units of physical wait, so the sum of the factors λ along that path is bounded, and the unsigned tree mass is at most one at each stop. The relevant time arguments all tend to infinity.

Taking limsup of |f|, the two ordered pairings give
```
limsup |f| ≤ (1−c_ρ'') limsup |f| + O_ρ(ζ) .
```
Take t to infinity at fixed ζ, then ζ→0. This proves A(X)∼V(X). More generally the same proof gives an O_ρ(limsup|η|) bound for the log count error if the latter relative error is sufficiently small; constants need not be uniform as ρ→0. What matters is positive overlap on a full interval of **physical landing times**, not equality of the two discrete meshes.

Archive links: [irrational near-meetings](https://github.com/eliottcassidy2000/math/blob/c02edcd1f59b913d1ed16c06d11a25815079ed8f/research/hardy-littlewood-far-edge-complete-delay-dichotomy.md) provide the ordered monotone comparison; [root-conditioned Chowla levels](https://github.com/eliottcassidy2000/math/blob/795ad775e74b64bda13b8f2ffb7cdfef1b55d1ed/research/hardy-littlewood-twin-deficit-from-root-conditioned-chowla-level.md) give a separate way of isolating the missing arithmetic cancellation; [the K44 relative traversal frontier](https://github.com/eliottcassidy2000/math/blob/1b815352fdb7b787e95e58f7fa2f42cbdcc411d6b47235215dbf378e51/research/k-even-bipartite-rectangle-open-path-traversal-frontier.md) is an unrelated setting where allowed physical traversals matter beyond formal connectivity. The power-width four-prime asymptotic itself remains open.
