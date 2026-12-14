# The sextic rotation torsor has obstructions at infinity and at 2

The [sextic rotation quotient](https://github.com/eliottcassidy2000/math/blob/4530a6bd4eaaaf4c647e5afe66e0c2f343e80b99/research/fermat_sextic_pascal_triple_two_elliptic_traces_real_torsor_20261214.md) is the genus-one curve
```
C: y²=f(z)=−27z⁴+110z³−177z²+102z−19
E=Jac(C): Y²=X³−1275X−17450.
```
It has no real point, as the rotation quotient argument already shows. The exact finite-place obstruction is at 2. More precisely, for any finite K/Q₂, C(K) is nonempty **if and only if the residue degree of K/Q₂ is even**. Ramification alone does not remove the obstruction.

**Two dyadic charts give an exact failure.** On the integral z-chart, f(z) is always 5 mod 8, as evaluation at the eight residue classes shows. On the reciprocal chart f⁎(t)=t⁴f(1/t) is also identically 5 mod 8 on Z₂ (in particular for t∈2Z₂ and at infinity). Those two charts cover the base projective line, so no target is a 2-adic square. On the other hand z=0 gives −19≡5 mod 8. Its square root generates Q₂(√5), the unramified quadratic extension, since x²−x−1 gives that extension and −19/5 is 1 mod 8. Hence the class is nontrivial over Q₂ and dies over its unramified quadratic extension.

**Why every ramified extension with odd residue degree still fails.** The above two charts alone do not establish this. For E the invariants are c₄=61200, c₆=15076800 and Δ=2^16·3³·5⁴. In particular v₂(j)=−4, and −c₆/2^6=−235575≡1 mod 8 is a square unit. It follows that E is a split Tate curve over Q₂: the Tate parameter with this j is defined over Q₂ by inversion of the j-series, the Tate model has −c₆≡1 mod 8, and the possible quadratic twist between the two curves is determined by the square class of c₆. The odd cube factor on c₆ under a twist makes the twist trivial here. See [Tate's p-adic uniformization theorem](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0023/PPN356556735_0023.pdf#page=197).

For any finite K/Q₂, Tate uniformization and Hilbert 90 give the natural injection
```
H¹(K,E) ↪ H²(K,Z) ≅ H¹(K,Q/Z) = Hom_cont(G_K,Q/Z).
```
It is the connecting map from 0→q^Z→G_m→E→0 with q∈Q₂; the last identification uses 0→Z→Q→Q/Z→0 and vanishing of higher continuous cohomology of the discrete trivial module Q. The character attached to C is nonzero and restricts to zero over the unramified degree-two extension. Therefore it is exactly the nontrivial unramified quadratic character. Over K it restricts to zero if and only if the residue degree is even, proving the criterion. In particular all six ramified quadratic extensions of Q₂ retain the obstruction.

**Other places and consequences.** At 3 take z=1, f(1)=−11≡1 mod 3; at 5 take z=0, f(0)=−19≡1 mod 5. The unit square roots lift. At p>5 the smooth genus-one model in the marked quotient proof has F_p-points by Hasse and a smooth lift. Thus the only obstructions over Q are exactly 2 and infinity. A number field is everywhere locally soluble for this torsor precisely when it is totally imaginary and has even residue degree at every prime above 2. That is a local criterion, not a claim about global points over all such fields. Globally Q(√−3) does split it: the two points at infinity have Y/Z²=±√(−27) on the reciprocal chart. The global period and index are both 2, since the torsor is nontrivial and has a closed point of degree 2.

The finite-field trace of the smooth genus-one quotient at good primes agrees with its elliptic Jacobian and cannot record this unramified local character at a bad prime. Keeping the torsor and its local branch data, rather than just its good-prime trace, is essential.
