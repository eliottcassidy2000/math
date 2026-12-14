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

## Exact cost from the unshifted chart, not an externally supplied prefix

Let D≤n be the requested digit precision and t=v_ℓ(m)<n, already measured by the original chart. Costs below count **additional** charts. If D≤t no query is needed. For D>t the exact worst-case costs (given t, with arbitrary units allowed) are
```
ℓ≥5 odd:  1 + max(0, ceil((D−t−s)/s));
ℓ=3:      max(0, ceil((D−t−1)/s));
ℓ=2:      max(0, ceil((D−t−3)/s)).
```
If the original valuation is saturated at n, it already gives all requested digits. These formulas count a linked shift as one complete chart, not one cyclic count.

The difference is the unshifted orbit. At odd ℓ its thickness unit is known modulo squares, hence the first nonzero digit is read up to Legendre sign. At ℓ=3 this uniquely names that digit. At ℓ=2 the odd thickness unit is read modulo 8, or to the available depth if shorter. Thus at 3 and 2 one begins with a full prefix of precision b=min(n,t+1) or min(n,t+3), respectively. Apply the cancellation step directly, even when b−t<s: its upper-bound proof only needs b>t. At odd ℓ≥5 the first digit still has at least two possibilities; take the unit offset to start at b=min(n,t+s).

For the lower bound, use pure uniformizer classes. At ℓ=3 and 2, the unshifted transcript on thickness is exactly the full ball of that initial precision. At odd ℓ≥5, for *any* first offset choose a first nonzero digit in the specified Legendre class that avoids cancellation at depth t+1 (if v_ℓ(d)≠t there is nothing to avoid). On some full subball modulo ℓ^min(n,t+s) the initial and first linked transcripts are then identical: between any two points in the ball choose α divisible by ℓ^s using their ratio at valuation t; the comparison equation for d is solvable since v_ℓ(m+d)=min(t,v_ℓ(d)) or equals t in the no-cancellation case. Nonzero d=0 is not required; a duplicate zero offset cannot improve the read. Thus before the first offset not even digit t+1 is fixed, and after it a whole ball to depth t+s can remain.

After either initialization, apply the residue-ball adversary, as in [Euler's post-anchor theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/7c5f0ada6b4f63a3e7468a326eb5ba5af77d4240), even if the initial b−t is smaller than s. Given a maintained ball at depth B>t and the next d, choose a subball at depth min(n,B+s) where v_ℓ(m+d)≤B if v_ℓ(d)=t, by avoiding the one deeper cancelling digit if necessary. All its members admit the same extensions of the transcript: their ratio lets one choose α divisible by ℓ^(B+s−t), hence at least ℓ^s, and the new comparison congruence is solvable for near-identity linked square roots. When the offset has unequal valuation the claim follows from the min of valuations. Old transcripts agree by induction on a subset of the previous ball. Saturation at n needs no lower bound. This retains an entire ball after each queried chart, so the algorithm cannot guarantee more digits than the formulas. In particular at 3 and 2 a separately purchased unit anchor is not optimal: the unshifted square data themselves seed the first linked jump.
