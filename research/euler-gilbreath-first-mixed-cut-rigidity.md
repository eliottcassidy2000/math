# Rigidity of the first mixed Gilbreath cut failure

This extends [Kaczynski’s sharp threshold](https://github.com/eliottcassidy2000/math/blob/c9264fe1a8b243c48ed9fe726d997f4394214745/research/gilbreath-near-saturated-ground-isolating-cut-threshold.md) and [two-ended renewal](https://github.com/eliottcassidy2000/math/blob/f7d38b37a620e0b9abcd354f2ef454dc18f71041/research/gilbreath-two-ended-gap-renewal-and-global-exact-bank-count.md) one deficit beyond the regime where isolated transitions suffice. This is the latent fixed-bank model.

Let u=T−1≥5 be odd, M=K−T, δ=K−d, d≥2u, b=d−2u. A degree-optimal candidate has all transition contacts, δ omitted neutral contacts in each ordinary row, and b bought ground–neutral lifts. Take an opposite-color interval cut with ground on one shore. Let that shore contain k ordinary transitions and n neutrals, and the other shore l=u−k ordinary transitions and M−n neutrals. The exact smallest cut weight over the degree-optimal candidates is
```
(k+2)l + l(n−δ)_+ + k(M−n−δ)_+ + (b−2n)_+ .
```
Each row spends omissions on its own crossing opportunities first, and ground can hide exactly min(b,2n) purchases on its own shore. These choices are independent, proving both directions.

At the first deficit where mixed cuts can fail, δ=2u−3, there is a full characterization:

* A mixed failure requires l=3, M=2δ and n=δ. Indeed the previous bound protects every other odd l between 3 and u−2, since (u−l+1)(l−1) is at least δ when l≥5 (endpoints give 4u−16 and 3u−9). For l=3 subtract the previous lower bound d−1 from the new one. Ignoring the nonnegative ground term, the difference is 3(n−δ)_+ +(u−3)(M−n−δ)_+ −(M−2δ). For M<2δ it is at least 2δ−M; for M>2δ it is at least (min(3,u−3)−1)(M−2δ). For M=2δ it vanishes only when n=δ.
* At equality, all ordinary rows buy precisely the contacts on their own side. All b=u−2 lifts purchased by ground must lie on its side. The cut weight is d−1. All isolating cuts nevertheless pass: each neutral has at least two ordinary contacts; isolating one ordinary transition hides at most one while exposing at least one, and isolating ground hides at most two while exposing at least two.
* The failing cut is unique for each such bank. The omission sets recover the two row blocks and their respective neutral shores; the nonzero ground purchases identify the ground shore.

Consequently the isolated-end renewal count is already exact at δ=2u−3 unless M=2δ. In that exceptional size subtract exactly J binom(2δ,u−2), where J counts the actual cyclic intervals containing three ordinary transitions, δ neutral marks and no ground. This counts distinct physical cuts, with no division by orientations, because the ground picks a side. At T=6 the per-cut correction is binom(14,3)=364. It is zero unless the circle actually has such an interval. The result is about interval tests, not primality or Gilbreath's leading wall.

Archive draws: [marked endpoint matrix gluing](https://github.com/eliottcassidy2000/math/commit/1bd2b1a241e0965648fdff9cdfa83262cdef5bac) suggests fixing the crossing rectangle before charging it; [thirteen-name triple-design cut banks](https://github.com/eliottcassidy2000/math/commit/98ba12b63aef7b18ad81b2fac58eb1a96f99295b) suggests identifying a minimum bank from its forced row types; [the 24-site signed cut trade](https://github.com/eliottcassidy2000/math/commit/0f538762d2ba73f864b9dd266506250a3ee764a1) suggests counting the physical copies only after the cut has been recovered.
