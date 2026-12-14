# Adaptive linked Tate charts buy s digits per cancellation

[Euler's linked-chart theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/5c5d561b1b22d7c5c1f8e36b06067b34601bc5ad) needs exactly ℓ^h **fixed** charts (including the original) to read thickness modulo ℓ^(s+h), where s is the linked square-scale precision. Adaptive shifts instead suffice with
```
2 + max(0, ceil((h−t)/s)),   t=min(v_ℓ(m),n),
```
charts, including the original, at measurement depth n≥s+h. This is an upper bound for the full adaptive game, not a claim of its exact minimax value. With a prefix externally known, a single additional shift buys exactly s further digits in the worst case, until the precision ceiling.

## The cancellation step

Use the partially linked model of [Gauss](https://github.com/eliottcassidy2000/math/commit/b6ae4ce59f286143a6513a325df22b890c6f3626): in R=Z/ℓ^n, write Q=(m,U) and E=(1,0). Two candidates compared on the original chart satisfy Q'=A_0Q with A_0 square. At offset d their square multiplier differs from A_0 by δ_d∈ℓ^s R, where s=r for odd ℓ and s=max(3,r+1) at 2 for positive root-link depth r. Put α=1−A_0. The necessary equations are
```
dα=δ_d(m+d),     δ_d U=0.
```
They are sufficient if the chosen square roots respect the link, which is automatic for the near-identity choices used below.

First compare at a unit offset, say d=1. The congruence forces α∈ℓ^sR, regardless of U or the result of the individual test. The unshifted chart already determines t since A_0 is a unit. Thus the transcript fixes m modulo ℓ^min(n,s+t). If t≥h this suffices.

Now suppose the transcript already determines m modulo ℓ^w with t<w<n. Choose d≡−m mod ℓ^w using that common prefix. Then v_ℓ(d)=t and m+d is divisible by ℓ^w. The next transcript forces dα∈ℓ^min(n,s+w)R, and therefore mα in the same ideal since d and m have equal valuation. All candidates now give m modulo ℓ^min(n,s+w). This is a legitimate adaptive choice: the offset depends on the common residue of all previous candidates, not on the unknowable representative. The decoder can simply propagate finite candidate residue classes. Iterating from w=s+t gives the claimed bound. No additional root label or change of observer between charts was used. The same final congruence also determines the Kummer vector modulo ℓ^max(0,min(n,s+w)−t) at that step, though the thickness coordinate can have t more digits.

## One-step sharpness, with explicitly limited side information

Give the decoder the correct residue modulo ℓ^w for free, with its known t<w, and the unshifted chart, but no other shifted chart. Assume s+w<n. For any single chosen offset d one can pick an m in that residue class with v_ℓ(m+d)≤w (if earlier cancellation already fails, any m works; otherwise choose the next digit not to cancel). The choice of d may depend on the unshifted class: to make that constraint harmless, restrict to pure uniformizer parameters. All m in the prescribed prefix give the same unshifted square orbit, since the ratio of any two is 1 mod ℓ^(w−t); at 2 use w−t≥3. At the protocol's actual starting stage one has w−t≥s and hence that dyadic condition.

Set α=ℓ^(s+w−t), U=0, and take m'=m(1−α) in R. They agree in the supplied prefix but differ at exactly valuation s+w. If v_ℓ(d)=t, the chosen bound v_ℓ(m+d)≤w gives v_ℓ(dα)≥s+v_ℓ(m+d). If the valuations differ, use v_ℓ(m+d)=min(t,v_ℓ(d)), giving the same inequality. Thus δ_d∈ℓ^sR can satisfy the shifted comparison. Both A_0=1−α and A_d=A_0+δ_d are square principal units with square roots linked at r, by the same odd/dyadic square image formula. Positive representatives give actual parameters. Hence that single move cannot guarantee ℓ^(s+w+1) precision from just that side information. Earlier adaptive transcripts could constrain more than a congruence; the argument deliberately does not assert an additive multi-step lower bound.

Independent shifts still have the separate [Paley digit game](https://github.com/eliottcassidy2000/math/commit/57a95adc6d1ace5f6cebcdc0d4ae20579dbd56f6). Adaptivity here uses remembered overlap to choose a cancellation, and not merely the Legendre label of one digit. No supplied height bound is inferred, and the model assumes access to the shifted marked charts rather than just the original parameter.
