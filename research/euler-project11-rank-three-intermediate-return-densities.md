# Every intermediate rank-three projective density is realizable

The [sharp lower density construction](https://github.com/eliottcassidy2000/math/blob/0e919eb5b9ed1a76c58b4cc48e40cf30830752c1/research/euler-project11-primary-projective-clock-sharp-density.md) and [the general projective clock](https://github.com/eliottcassidy2000/math/blob/0f173b8fe8029bd46290e6604407fa0e0be47e87/research/project11-primary-cancellation-projective-return-clock.md) leave room for intermediate periods between the mod-p^s and mod-p^(s+e) return classes in rank three. All intermediate powers really do occur, at any prime, for slope e and phase s≥e+1.

For 0≤j≤e take the companion of
    
    X³ − p^(s+j) X² − p^s X − 1.

Its projective order mod p^s is 3, since mod p^s it is the 3-cycle on the basis. The cubic return is I+p^s B with B=C+p^j C². Mod p^e, C is still that same cycle S because s≥e. For any positive integer m, binomial expansion gives

    (I+p^s B)^m = I+m p^s B  mod p^(s+v_p(m)+e).

Indeed for index i≥2 the extra valuation beyond s+v_p(m) is at least (i−1)s−v_p(i)≥e. Hence the second coordinate of (C³)^m e_3, the one tested at precision p^(s+e), is congruent to m p^(s+j) modulo p^(s+v_p(m)+e), since S e_3=e_1 and S² e_3=e_2. For v_p(m)<e−j, its valuation is exactly s+j+v_p(m), so the test fails. For v_p(m)≥e−j both the mod-p^s and mod-p^(s+e) requirements pass. This includes j=e, where the second coordinate is always invisible at that precision.

Thus maximal loss occurs precisely at n≡−1 mod 3p^(e−j), for every j=0,…,e. The marked return can be any of these densities even though the full projective order mod p^(s+e) is always 3p^e: the first coordinate of B e_3 is a unit, so it witnesses the full order by the same expansion. The example separates the depth of the geometric-looking return from the depth charged by the specific coordinate flag. It is an ordinary companion calculation only.
