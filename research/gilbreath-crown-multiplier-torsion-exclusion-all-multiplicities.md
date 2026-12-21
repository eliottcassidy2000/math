# Multiplier torsion is automatically absent for every exact-(a−1) crown

Extend [Euler's prime-multiplicity exclusion](https://github.com/eliottcassidy2000/math/blob/311f7bd246d0d6178597beddbc7a24035f7c1ad4/research/gilbreath-even-shore-no-multiplier-torsion.md) to composite multiplicities.

Let G be a finite abelian group, A,B disjoint nonempty binary sets, a=|A|≥2, q=a−1, and A^-B=q(J−1). Put C=G∖B, so A^-C=J+q[0]. For any prime p|q, the characteristic-p Frobenius calculation gives
    (pA)^- C = J+pE
where pA is a multiset (collisions retained), E is nonnegative integral, and its total mass is q/p. We make no assumption that p is coprime to |G|.

Suppose H=pG is proper. Sum this comparison over each coset L of H. Because pA is supported in H with augmentation a, we obtain
    a |C∩L| = |H| + p E(L).
Since gcd(a,p)=1, every E(L) is congruent to the same residue mod a. But all E(L) lie in [0,q/p], and q/p<a. Therefore **all E(L) are equal as ordinary integers**, so all |C∩L| are equal. The projection of C to G/H is a constant vector.

Now project the original exact comparison A^-C=J+q[0] to G/H. The left side is constant (convolution with a constant vector); the right side is |H| J_(G/H)+q[0], nonconstant on a nontrivial quotient. Contradiction. Thus H=G and p∤|G|.

Consequently *every* exact-(a−1) translation crown, even or odd shore, has gcd(q,|G|)=1 automatically. The earlier Fourier orbit comparison applies at every p|q, proving (after centering) pA=A and pC=C in each case. All the even-shore classifications under this coprimality hypothesis are therefore unconditional.

This is not a full plane equivalence for even a because 2 need not be a multiplier; a=2 is the familiar counterexample (arbitrary odd cyclic clock, complement larger than A). It does remove the only torsion assumption from the characteristic-p integral comparison itself, for composite as well as prime q.
