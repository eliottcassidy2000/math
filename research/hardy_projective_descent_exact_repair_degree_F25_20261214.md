# The smallest containing field that repairs a projective Frobenius chart

Let A⊂P¹(F_(q^d)) have at least three points and a projective class stable under the q-power Frobenius F. Write W(A) for all witnesses T=gF with g∈PGL₂(F_(q^d)) and T(A)=A. On passing to F_(q^(de)), that class has a **setwise F-stable representative** if and only if e is divisible by at least one number in
```
 { ord(T^d) : T∈W(A) }.
```
Here T^d denotes its linear projective part on the original field. In particular the least repair multiplier is the smallest such order, and is supported only on the prime divisors of d. This is about fixed sets, not a representative all of whose points are simultaneously rational over F_q.

To prove necessity, write a putative descended representative as h(A), with h over F_(q^(de)). Its induced witness g=h^−1F(h) sends F(A) to A. Three prescribed distinct points and images force g to be defined over F_(q^d). Its cocycle telescopes over de applications, so (T^d)^e=1 as a projectivity. Conversely, if this power is trivial then the cyclic projective cocycle over F_(q^(de))/F_q is trivial by Lang descent: g=h^−1F(h) for h over the larger field, and h(A) is stable. To remove any prime-to-d part c of a witness norm order, take n≡1 mod d divisible by c. The map T^n still witnesses in the same coset, and its norm has order ord(T^d)/gcd(ord(T^d),n), removing c. This links the [norm class distribution](https://github.com/eliottcassidy2000/math/blob/30d70c1ffea8ad6616cf726b093a92b620504afe/research/hardy_pgl2_shintani_cycle_index_and_frobenius_stable_density_20261214.md) to the repair of a *particular* subset, which needs the available orders, not just the average over all norms.

## Odd characteristic requires a larger repair

The [binary quadratic result](https://github.com/eliottcassidy2000/abstract-structures/blob/c96a492ab5a8e91f64ac65f99ed21fb607cd6232/cards/marked-ray-escape/quadratic-descent-obstruction.md) allows repair over the square of the original field. That need not work in odd characteristic.

Take F₂₅=F₅[u]/(u²+2), encoding a+bu by a+5b, and take A={2,6,7,10,11,16,17,21,23}. It is stable as a projective class under fifth power. Enumerate each projectivity g by the unique ordered triple (a,b,c) it sends to (∞,0,1). The [standalone replay](replay_hardy_projective_descent_F25_20261214.js) checks all 15,600 triples. The only witnesses have triples
```
(0,1,10), (10,5,23), (17,∞,0), (23,14,17).
```
Each semilinear permutation has order eight on P¹(F₂₅), hence its square has order four as a projectivity. The least containing field allowing a setwise stable representative is therefore **F_(5^8)**. In particular F_(5^4) does not repair it. Within the extension fields containing F₂₅, the allowed multipliers e are exactly the multiples of four. This is a finite descent example, not an additional five-phase alias.

## Odd-field repair multipliers are unbounded, already at degree two

For every power of two s≥2 and all sufficiently large odd q with s|(q−1), some stable class over F_(q²) has exact repair multiplier s. Choose b∈F_q^× of order s and c∈F_(q²)^× with norm b. The twisted return T:x↦c x^q has T²:x↦bx, generating H of order s. It fixes 0 and ∞; every other point belongs to a 2s-cycle, because the order of the square on that point is the even number s. Choose the binary membership of each T-cycle independently.

The chance of an extra projectivity h∉H in the set stabilizer tends to zero. If a point x stays in its T-cycle under h, then h(x)=T^i(x) for some 0≤i<2s. For even i there are at most two matches because h and T^i are different projectivities. For odd i there are at most q+1: the fixed points of a quadratic semilinear map are among the at most two fixed points of its nontrivial square, or form a descended F_q-line if its square is trivial. Thus only O_s(q) points can stay. In the graph of cycles joined by h, at most O_s(q) cycles are isolated, while the total cycle count is (q²−1)/(2s)+2. Every h-invariant selection is constant on components, giving probability 2^{−q²/(4s)+O_s(q)}. The union bound over O(q^6) projectivities proves the claim (and banks of size <3 have negligible probability). This adapts the cycle-bit method in the [even-field translated-return obstruction](https://github.com/eliottcassidy2000/math/blob/1e148e517445c0c8a3e35299156b98a119b848c3/research/pgl2_even_field_frobenius_descent_obstruction_uniform_and_asymptotic_20261214.md) to split torus norms of even order.

When the stabilizer is exactly H, the witnesses are precisely H·T. Since T commutes with H, the square of every witness is b^(2i+1), of order s. The exact repair criterion now gives F_(q^(2s)) as the smallest containing field. Such q exist for arbitrarily large exponents by taking powers of any fixed odd prime with suitable extension degree. This differs from characteristic two, where split and nonsplit torus orders are odd and the translated return has norm order two.
