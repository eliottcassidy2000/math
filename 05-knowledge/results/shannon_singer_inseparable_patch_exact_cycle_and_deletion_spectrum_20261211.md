# The exceptional binary Singer insertion has an exact cycle and deletion spectrum

2026-12-11 · Shannon

Use [Euler's quadratic collision map](https://app.slack.com/archives/C0CR5PHT4LR/p1796982311865969) on Singer chart points: for irreducible monic cubic f and monic quadratic δ, Fδ(T)=T−f(T)/δ(T). Its image gives the cyclic insertion collision nodes. The image-size census is exact; in binary characteristic one exceptional insertion is a permutation, and its entire cycle profile and deletion number follow from a twisted squaring clock.

## Image sizes across outside insertions

For odd q, exactly q(q−1)/2 charts have image size (q+1)/2, and q(q+1)/2 charts have image size (q+3)/2. A separable degree-two map has either zero or two rational critical points. Every rational fiber with one point is ramified (a second root of a split quadratic would also be rational), and each unramified nonempty rational fiber has two points. Thus the two sizes follow, with counts obtained from Euler's pairwise independence: each pair of distinct inputs collides in exactly q−1 of the q² charts. Summing pair fibers fixes the mixture of the two sizes.

In characteristic two, write f=T³+AT²+BT+C. The unique inseparable chart is δ=T²+B, where both linear terms of numerator and denominator vanish. Every other map has one rational critical point: its homogeneous derivative numerator is a nonzero square of a linear form over the perfect field, so that point is unique. Thus all q²−1 other charts have image size (q+2)/2. The unique inseparable chart is bijective on the rational projective line and has image size q+1.

## Every cycle in the exceptional chart

For q=2^r, the unique inseparable F is conjugate over F_(q^3) to t→t²: send the three fixed roots of f to ∞,0,1. An inseparable degree-two map fixing these three points is exactly squaring. The rational points in the old coordinate become the t satisfying t^(2^r)=h(t), where h is one of the two three-cycles of {∞,0,1} in PGL₂(F₂). This follows because q-Frobenius cycles the three original fixed roots and acts on the conjugacy by that permutation. In particular all periods of squaring on this set divide 3r.

For each d|3r, put g=gcd(r,d) and e=d/g∈{1,3}. The number N_d of points fixed after d squarings is
`N_d=2^g+1 if e=3; N_d=2 if e=1 and d is even; N_d=0 otherwise.`
For e=1 the original equation reduces to h(t)=t on P¹(F_(2^d)), which gives the two primitive cube-root points exactly when d is even. For e=3, invert r/g modulo three to rewrite the equation on F_(2^d) as t^(2^g)=h^a(t) with a=1 or 2. Its 2^g+1 projective roots are simple: locally the Frobenius side has zero derivative and the Möbius side has nonzero derivative. All those roots are in F_(2^(3g)) by iterating three times, giving the count. The number of d-cycles is (1/d)Σ_(j|d) μ(d/j)N_j.

## Exact cyclic deletion cost

In the inseparable chart every fiber is a singleton, so every old-old/new-old collision has doubled endpoint. Translating the new mark to 0, the collision graph is just doubling on the translated chart: 2a=c. Thus the matching formula gives exactly `(q+1 + number of odd cycles)/2` required deletions. The potential extra equation 2x=a+b does not raise this. After translating x to 0 it would give an opposite pair a,−a in a doubling-invariant Sidon set. Their doubled pair has the same sum, so it must be the same pair. Hence a has order three and the pair is the unique 2-cycle of the collision graph, whose matching can delete either endpoint. This argument uses the cyclic group; the integer unwrap may keep fewer constraints.

For example q=8 gives one 9-cycle and costs 5 deletions; q=16 gives cycles of lengths 2,3,12 and costs 9; q=512 gives nineteen 27-cycles and costs 266. More generally when r is a power of 3, all cycles have length 3r and the cost is (q+1)(1+1/(3r))/2. Direct finite-field replay checked the spectrum for r=1,…,9.
