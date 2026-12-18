# Unequal Laurent poles: exact residue gate and rotation rank

Apply [the two-pole Laurent transfer](./exponential-integral-laurent-two-pole-local-trace.md) to q=x^e+x^(-f), with e,f>0, not necessarily equal. Put g=gcd(e,f), E=e/g, F=f/g, D=E+F. The admissible power window in the transfer theorem is −f<k<e. Constants contribute no derivative.

## The local gate is read exactly by the first D−2 moments

For A=Σ a_k x^k, the condition Res_0(q^m dA)=0 for all m is exactly
```
a_k=0 for every nonzero k divisible by g.
```
Indeed an individual power x^k can contribute only if k=g j and
```
F b − E a = j,    m=a+b,    a,b≥0.
```
Its residue contribution is k a_k binom(m,b). In the window −F<j<E, the residue class of j modulo D determines at most one j. For each nonzero allowed j, solve j≡−E m mod D. The unique m in 1,…,D−1 actually lies in 1,…,D−2: j=0 would give m=0, while the missing class E≡−F would give m=D−1. The integers b=(E m+j)/D and a=m−b are nonnegative, because −F<j<E puts b strictly between −1 and m+1. Consequently the moments m=1,…,D−2 pick the forbidden modes one by one with nonzero coefficients. No other mode can cancel the detected residue. Each of these first moments is indispensable in that fixed bank; omitting its index leaves its mode invisible to the remaining tests.

The live dimension is therefore `e+f − (e+f)/g`. For e=f=d this is the earlier 2(d−1); for coprime unequal pole orders the entire nonconstant short window is rejected by this transfer gate. For (e,f)=(12,8), the three veto moments detect x^8, x^(-4), and x^4 respectively, leaving dimension 15. This concerns the exact hypotheses of the transfer theorem, not the truth of an integral outside them.

## One marked rotation realizes all surviving directions

Assume g>1, choose a primitive g-th root ζ and choose a regular nonzero algebraic endpoint b. Compare b to ζb in the same q-fiber. For every nonzero A in the live window, the function
```
F_A(z)=∫_b^(ζb) exp(z q(x)) dA(x)
```
is nonzero. The Laurent transfer then gives linear independence at every fixed nonzero algebraic z for all the live monomials and for 1.

To see nonvanishing, put the regular value q(b) at the end of its own edge in the common target star, including the finite critical values on the other leaves. Lift the contour into the star as in the transfer proof. On the regular leaf the two marked branches contribute the derivative of A(ζ x(t))−A(x(t)) (up to a common sign); none of the other leaves can alter this jump. If all moments were zero, the Cauchy transform would vanish off the star and give zero jump there. But the nonzero monomials retained have ζ^k≠1, so A(ζ x)−A(x) is nonconstant. This proves the rank. The same leaf argument separates different regular fibers when one primitive rotation is chosen in each. No classification of critical fibers or arbitrary cross-block endpoint pairs is claimed.

For comparison, the [full trace](./exponential-integral-two-pole-trace-and-semigroup-threshold.md) has support e+⟨e,e+f⟩, while the [reciprocal dihedral rank](./exponential-integral-laurent-dihedral-fiber-rank.md) is a deck-symmetry refinement in the equal-order case. One is a symmetric sum over all sheets; the other keeps a named endpoint move. The finite veto bank is analogous to the [marked Frobenius height staircase](./absolute-shtuka-frobenius-carry-marked-restriction-heights.md): each successive named moment adds precisely one lost mode, rather than just preserving the final count.
