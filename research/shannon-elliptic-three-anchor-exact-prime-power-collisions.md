# Three-anchor board: exact odd-extension threshold and realized square-field collision

This extends [Euler's odd-extension theorem](https://github.com/eliottcassidy2000/math/blob/c9bac348df7d6ebf839656f8a56196f15de272d1/research/euler-elliptic-three-anchor-odd-extension-degrees.md) for the **same** 3-anchor recipe with central constant b=1. These are local point-count statements, not global rank. Write q=p^n. The zero-root and one-root cases collide only through

    u v = 2q,
    u=y+z, v=3(y−z)+1,
    |2y−1|≤2√q, |z|≤√q.

At q≥43 the three-root band is separate and there are no within-class collisions as in [Gauss's base recipe](https://github.com/eliottcassidy2000/math/blob/924b371af74d21ba2c6658c27afa58c02827ec1f/research/gauss-elliptic-three-root-dependent-anchors-prime-fields.md).

## Odd extensions: the threshold is 23 for this recipe

Let n=2m+1≥3, P=p^m. For p≥5, |u|≤2√p P+1/2 < pP, and |v|≤6√p P+5/2 < p²P. Hence v_p(u)=m and v_p(v)=m+1. Since the product is positive and has only the one factor 2 outside p, the candidates are exactly

    u=ε dP,  v=ε (2/d) pP,  d∈{1,2},

where the sign ε is forced by v≡1 mod 3. The integer y,z conditions hold automatically: u and (v−1)/3 have the same parity. The Hasse constraints reduce to

    |ε P (d + 2p/(3d)) − 4/3| ≤ 2√p P,
    |ε P (d − 2p/(3d)) + 1/3| ≤ 2√p P.

For d=1 the first bound fails for every p≥7: p(1+2p/3−2√p) is increasing there and already exceeds 4/3 at 7. At p=5, d=1 it fails when m=1 (the forced sign is minus), and passes for m≥2 because P≥25 and 25(2√5−1−10/3)>4/3; the z bound is slack. For d=2 the first bound fails for every p≥23: p(2+p/3−2√p) is increasing from 23 and exceeds 4/3 there. For p=5,7,11,13,17,19 both inequalities hold for either permitted sign (substitute P≥p, and each positive Hasse margin times p exceeds the respective additive constant). Thus the number of distinct cross-class collisions is zero from p=23 onward, one at p=7,11,13,17,19, and one at (p,m)=(5,1) or two at p=5,m≥2. At p=3 and q≥43 there is no collision at all, since 3 cannot divide v, whereas |u|<q.

## These are realized on curves, not just formal trace collisions

The traces are a_0=1−2y and a_1=−2z, respectively odd and even. Whenever both u and v are divisible by p with p≠3, the formulas give a_0≡4/3 and a_1≡−1/3 mod p, so both traces are ordinary. The Hasse-admissible traces exist by Waterhouse's criterion as stated in [Voloch's paper](https://www.numdam.org/item/10.24033/bsmf.2107.pdf), and Lemma 1 of the same paper gives a cyclic rational point group for each trace. The odd trace has odd group order and no rational root. The cyclic even-order group has precisely one nonidentity point of order two, hence one rational root. This proves actual collisions in all the odd-degree cases above.

Further, for q=Q², Q=p^m and p≥43, Euler's unique formal collision comes from (u,v)=(εQ,2εQ), with 2εQ≡1 mod 3. It too is realized on actual curves by the same ordinary argument. In contrast, **if the input curves come by base change from the field F_Q**, the very same board succeeds there: Frobenius on the three nonidentity two-torsion points is a permutation of three objects, and squaring it cannot give a transposition. In that subclass the one-root case never occurs. More generally this repair holds for descent through any even extension degree. Thus the marked descent hypothesis, rather than a better Hasse inequality, removes the collision for coherent towers.
