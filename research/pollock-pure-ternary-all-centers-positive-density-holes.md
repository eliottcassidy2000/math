# The whole pure ternary center ladder still misses targets

The [three-selector law for one ternary center](https://github.com/eliottcassidy2000/math/blob/fdad654b4b1d46b931c5a699fafe09e79135799c/research/pollock-ternary-centre-three-selector-geometric-law.md) extends to a simultaneous exclusion for **all** centers b=3^t, t≥0. Put a=3^s and choose a window W=[16a³,16a³+H] with H=a^(5/2). Even before testing representability by three squares, the fraction of W that can use *any* pure ternary center has limsup below **0.595**. Thus a positive share of the actual targets require another type of seven-term chart. No independence of different centers is assumed.

Set O(r)=(2r³+r)/3. A necessary test for a center b and a singleton r≥1 is
```
6O(b)+O(r) ≤ N ≤ 6O(b)+O(r)+12b(b−1)²,
N ≡ 6O(b)+O(r) mod 4b.
```
Every center b≥3a fails the lower bound for all N in the window. For b=a the linked theorem gives a limiting fraction less than 0.548, uniformly in the marked mod-four phase. We bound the union for b<a directly.

For every b≤a/3 and all sufficiently large a, a candidate r has r≥2a: indeed O(r)≥16a³−6O(b)−12b(b−1)²>O(2a). On r≥2a the derivative O′(r) is at least 8a². Write L=12b(b−1)². The possible real r interval has length at most (H+L)/(8a²). For any such integer r the target N ranges over an interval of length at most min(H,L) in one residue class mod 4b. Thus the count for center b is at most
```
(1+(H+L)/(8a²)) (1+min(H,L)/(4b)).
```
For any fixed d≥1 put b=a/3^d. Dividing the last bound by H and letting a→∞ gives limsup at most (3/8)·9^(−d).

To exchange this with the entire ladder, expand the bound. The product term divided by H is at most 2L/(32a² b) ≤ (3/4)(b/a)², since (H+L)min(H,L)≤2HL. The sum over the ladder of the other terms after dividing by H tends to zero: there are O(log a) constant terms, Σ_b L=O(a³), and Σ_b min(H,12b³)/(bH)=O(H^(−1/3)) by splitting the geometric sum at H^(1/3). The normalized tail d>D is therefore bounded by a geometric tail tending to zero. Finally
```
limsup simultaneous coverage ≤ bound for b=a + (3/8)Σ_(d≥1)9^(−d)
                              < 0.548+3/64 < 0.595.
```
This is a deterministic count of actual windows plus the one-center asymptotic. It rules out closing Pollock by simply adding every rung of the pure ternary ladder. It says nothing negative about mixed centers 2^u3^v, different pairing structures, or unrestricted octahedral sums.
