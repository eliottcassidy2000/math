# Maximal-distance physical banks with a transitional ground
In the [doubled transitional-ground observer](https://github.com/eliottcassidy2000/math/blob/4828ffe908967ba8854470be188503a2b5a89446/research/euler-gilbreath-binary-single-high-transition-ground-doubles.md), let K be the number of cyclic boundary marks, T>=4 the even number of transitions, and d=K the maximal possible distance. The number of minimum-size physical banks is exactly

    binom(2(K−T), max(0,K−2(T−1))).

This generalizes [Kaczynski's four-transition example](https://github.com/eliottcassidy2000/math/blob/4540a3d2df9f26ce9dbcf38baf0b4fb1edb3facd/research/gilbreath-transition-ground-excursions-and-finite-one-lie-capacity.md). It is independent of the lengths and placement of the monochromatic runs.

Proof. Each nonground transition has total physical degree capacity K, so every edge incident to any such mark is forced. This leaves ground degree 2(T−1). The count optimum therefore has exactly b=max(0,K−2(T−1)) more reads among the 2(K−T) distinct ground-to-neutral reads, with no other additions. It remains to prove each such choice works, not merely some balanced allocation.

Fix any circular arc from one opposite-colored candidate site to the other, viewed as a cut of the boundary marks. It contains an odd number of transition marks (each transition flips color). If both sides contain a nonground transition, every neutral has a forced contact across the cut. The transition-only contribution is at least T: put ground on the side with j transitions, 2<=j<=T−1, and there are (j+1)(T−j)>=T crossing reads. Thus the total is already at least T+(K−T)=K. Otherwise a side contains only ground among its transitions. Let u neutral marks also be on that side. The transition contacts contribute 2(T−1); each of the u neutrals contributes T−1 forced crossing reads. Let b of the additional ground reads be selected. At most 2u of them can lie within the cut side, so the cut is at least

    2(T−1) + u(T−1) + b − 2u
    = 2(T−1)+b+u(T−3) >= K.

This works even when both selected ground lifts use the same neutral mark. The argument also shows that at T>=4 all cuts with u>0 in the latter branch have strict slack over the degree requirement. At T=2 the sign changes: the loss of two ground lifts can outweigh the single forced contact, exactly where Kaczynski's prefix-excursion constraints and Catalan product arise. This is the latent observer, not a claim about consecutive primes.
