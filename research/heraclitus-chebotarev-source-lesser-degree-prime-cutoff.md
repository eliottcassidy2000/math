# A smaller prime-witness cutoff from the same Chebotarev estimate

The [reading edition, ZilberPinkHeights lines 509–539](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ec7d4a3024773785c58f0df750c826f779a2b979/Guides/ZilberPinkHeights.md#L509-L539), traces the source [M45190.w418043](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M45190.lean#L155-L208), from its Chebotarev hypothesis with constant 2 to a degree-one prime witness avoiding r. On the original source, [v708517](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M45190.lean#L83-L130) uses a factorial to count the bad primes, and [v952775](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M45190.lean#L132-L153) uses the scalar cutoff T^24. Keep the same Chebotarev hypothesis and desired witness, but replace the factorial by a disjoint residue-degree count.

Let h=[K:Q], n=[L:Q], d=log |disc L|, a=log r, T=n+d+a+2, m=[L:K], and δ be the prescribed conjugacy-class density. Assume r>=1, as in the source. If there is no witness of norm <=u², the degree-one ideals in the source count lie above rational primes dividing r. These contribute at most h ω(r) <= h a/log 2. Every other counted prime ideal has residue degree at least two and lies above a rational prime at most u. Above each such p, the identity sum of ramification index times residue degree = h allows at most h/2 of these higher-degree ideals. Consequently the source count c satisfies

    m c <= n (a/log 2 + pi(u)/2)
         <= n (2a+u/2).

Here pi is the ordinary rational prime count, and the last inequality uses only pi(u)<=u and log 2>1/2. The two counts are disjoint by residue degree. This argument works for ramification in K/Q too; it does not assume the rational prime splits into h distinct ideals. Use the same normalized Chebotarev lower side as M45190, namely δ(I−E)<=c with I=∫₂^(u²) dt/log t and E=2u(d+2n log u). The source's δ m>=1 transfers any strict inequality I>E+n(2a+u/2) to a contradiction. Thus we need only certify

    u²−2 > 2 log u · [ n(2a+u/2) + 2u(d+2n log u) ].

## An explicit bound for every T>=3

Take w=1+log T and u=128 T w². Then w>=2 and log u<=15w/4: use log 128<5, log T=w−1, and 2 log w<=3w/4. The last inequality follows by maximizing log w/w at e, with 2/e<3/4. Divide the RHS of the displayed target inequality by u². Since a,d,n<=T, it is at most

    (8L²+5L)/(128 w²) + (4T² L)/u²,     L=log u.

The first fraction is <=(225/2+75/8)/128=975/1024 (using w>=2). The second is at most 15/(128² w³)<=15/131072. Also 2/u²<1/100. The sum of these three explicit upper bounds is strictly less than one. This proves the required strict inequality for all source parameters. The resulting norm cutoff is

    16384 T² (1+log T)^4

in place of T^24. Only the terminal cutoff argument changes; this is not an unconditional effective Chebotarev result or a standalone Lean patch.

## Limiting scale of this comparison

For any fixed λ>8, u=λ T (log T)² also suffices for all sufficiently large T, uniformly in the nonnegative parameters with n+d+a+2=T. After dividing by u² the leading term is at most 8/λ times (log u/log T)², tending to 8/λ. The remaining terms vanish. The scalar comparison using I>=(u²−2)/log(u²) cannot lower the leading λ below 8 in a relaxation where n/T can approach one and one uses this Chebotarev error: the term 8u n(log u)² then alone exceeds u². This is a sharp scale for that relaxed numerical comparison, not a lower bound on any prime or a claim that a family of number fields realizes n/T→1. Replacing the source Chebotarev error or using extra arithmetic information would be a different route. The published source was used as a hypothesis and a type boundary, not to infer a geometric descent or the unpublished absolute shtuka.
