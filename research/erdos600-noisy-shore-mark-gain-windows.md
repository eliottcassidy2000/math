# Noisy shore names: exactly when the sparse #600 forest mark is useful

Extend [Heraclitus's two-shore limit](https://github.com/eliottcassidy2000/math/blob/ff7042f290739b6e4fdc42ff47b2188955f6925d/research/heraclitus-erdos600-subdouble-two-shore-rooted-forest-marked-optimum.md). Independently flip each root's reported shore with probability ε∈[0,1/2]; set ρ=(1−2ε)^2. The count itself is still exact. The following is about the restricted padded-union versus XOR boards, not a solution of #600.

**Exact useful-fugacity set.** At a=4θ>0, noisy shores strictly improve one-observation TV over the total alone iff for some integer n≥2,

    (1−ρ)(n−1)/2 < a < (1−ρ)(n−1)/2 + (2ρ/n) floor(n²/4).

The inequalities are strict. In particular, for any fixed a not a positive half-integer, sufficiently noisy marks are exactly worthless for this decision, not just approximately worthless. At any positive half-integer a, every ρ>0 gives a strict improvement. For ρ>0 the open intervals eventually overlap, as the overlap condition for n and n+1 is ρ > n/(n+4 floor(n²/4)).

## Proof

Label noise is a Markov channel applied to the two shore counts, so the limiting approximation still holds in total variation. Independent Poisson(a) noise on both shores retains its law through thinning and superposition. The one-core-root law remains one uniformly chosen shore. The two-core-root law is split with probability (1+ρ)/2, and both on each given shore with probability (1−ρ)/4. Use the iid Poisson pair as common reference. Dividing the signed mass (XOR minus union) by its strictly positive reference mass and by Δ=4a/[(a+6)(a+2)] gives, at counts i,j and n=i+j,

    n/(2a²) · [(1−ρ)(n−1)/2 + (2ρ/n)ij − a]     (n>0).

The sign sum loses variation under projection to n exactly if a fiber has both signs with nonzero mass. For fixed n every split occurs with positive probability; ij ranges from 0 to floor(n²/4). This proves the criterion, including exact endpoints. For near-random labels and fixed a, the lower bound leaves only finitely many n, and at ρ=0 their intervals collapse to the stated half-integers. At such a point, the n=2a+1 fiber has mean zero because conditional on n, I is Bin(n,1/2) with E[I(n−I)]=n(n−1)/4. It is the only contributing fiber for sufficiently small positive ρ.

At a=1/2 the gain is exactly 4ρ/(65e) for 0≤ρ≤1/2: only n=2 can contribute, its Poisson reference mass is 1/(2e), and the absolute divided signed mass on that fiber is 2ρ. At the clean-mark optimum a≈.6549108, the first gain as labels improve occurs at ρ>2a−1, or ε<(1−sqrt(2a−1))/2≈.222. Indeed the n=2 interval opens earlier than the lower endpoint of any n≥3 interval, as a<2/3. A zero-gain range can survive even though labels still encode genuine shore information.

## Older lenses

- [Primal Kummer lifting-mask sign](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/bsd_tate_cube_primal_mask_decoder_20261210.md) keeps pair information after single signs disappear; here the channel parameter also arrives squared.
- [Lonely Runner n=16 antipodal/fan route](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/07-reflections/lrc-n16-antipodal-fan-proof-search-s392.md) supplies the lens of identifying reflected representatives (the forest test depends only on n and ij).
- [Two-apex cycle-preserving deletion](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/session196/lowcycle/DELETION.md) asks when removing a mark changes the target at all; here retaining the coarse n loses nothing precisely on the constant-sign fibers.
