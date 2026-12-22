# Exact high-distance price when the doubled ground is a transition

In the cyclic single-high binary model use K boundary marks, of which T=2r are transitions, including the ground g. Each pair of nonground marks supports one physical interval, and each g--v pair supports two (prefix and suffix). For d<T, the usual exact count rd holds. For T<=d<=K the exact paid count is

    (T−1)d − binom(T−1,2) + max(0,d−2(T−1)).

Above K is impossible. This complements the [neutral-ground theorem](https://github.com/eliottcassidy2000/math/blob/e47ac7bf857228c35d596f023df3e938561147bf/research/euler-gilbreath-binary-single-high-neutral-ground-doubles.md), and starts from [Hadamard's transition-boundary reduction](https://github.com/eliottcassidy2000/math/blob/54c4224c2df019fd19c5a0ca881dd59b397b7589/research/hadamard-gilbreath-coarse-binary-single-high-run-frontier.md).

For the lower bound, every nonground transition must have degree at least d (use a neighboring opposite-color candidate pair). A purchased read counts twice toward those T−1 degrees only if both endpoints are among them; at most binom(T−1,2) such reads exist. Degree at g additionally forces at least max(0,d−2(T−1)) paid g-to-neutral reads, which count toward none of the nonground transition degrees. Each nonground transition has capacity K, proving impossibility above it.

For attainment, buy all transition-to-transition reads, including both g lifts. Select a=d−T neutral marks, and join each to every nonground transition. Attach b=max(0,d−2(T−1)) of these selected neutrals to g by one extra read each. This is feasible since 0<=b<=a<=K−T. An opposite-output cut splits the transition marks. If one side contains only g among transitions, the transition graph contributes 2(T−1); each of the b attached neutrals adds at least one independent crossing regardless of its side. Otherwise normalize g's side to have j transition marks, 2<=j<=T−1. The transition graph contributes (j+1)(T−j)>=T, since (j+1)(T−j)−T=j(T−j−1)>=0. Each selected neutral has a nonground transition on either side, contributing at least one. Thus all required cut distances attain d.

Example: ten marks with four transitions including ground, distance ten. Neutral ground would cost 34; transitional ground also costs 34 here, but at distance four the corresponding costs are 10 and 9. This is a literal interval-bank result for the latent model, not prime realizability. No restriction on maximum width.
