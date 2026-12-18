# Exact fault budgets for marked rotations and reflections in one Laurent fiber

The [dihedral fiber law](https://github.com/eliottcassidy2000/math/blob/856ec57a1c91aaf8eee814cca7daac17b15de375/research/exponential-integral-laurent-dihedral-fiber-rank.md) and [marked rotation repair](https://github.com/eliottcassidy2000/math/blob/939c54fe9dd39fe9a2585c4f7f8a235fdd0a4448/research/erdos-laurent-endpoint-rotation-restores-all-modes.md) give the clean model. The fault-tolerant version has an exact prime-by-prime law. Keep q=x^d+x^(−d), one regular basepoint b, and the same unknown Laurent primitive A supported on 0<|k|<d. A read is the integral at a fixed nonzero algebraic parameter on the named pair b→g(b), for g=ρ^s or g=ρ^s j (j is inversion). A corrupted read can replace that entire value arbitrarily.

Let n_p be the number of chosen rotations with shift divisible by p. Let r_(p,a) be the number of chosen reflections with phase s=a mod p. For a bank of k reads the minimum number of coordinates in which two distinct primitives differ is exactly

    D = k − max_(p|d) [n_p + max_a r_(p,a)].

It corrects any t wrong values and e known erasures iff D>2t+e. These are exact algebraic-value reads, not finite-precision distance estimates.

## What a common blind space remembers

By the pinned same-fiber law, a difference B is invisible for g exactly when B∘g=B as a Laurent polynomial. Pick one live frequency k₀ of B; on span(x^k₀,x^(−k₀)) the rotation is diagonal. To fix a nonzero vector there, a rotation's shift must be zero modulo m=d/gcd(d,k₀). A reflection, if it fixes that vector at all, specifies one residue class of its phase modulo m, since it exchanges the two coefficients with reciprocal root-of-unity factors. Every invisible read therefore belongs to a single bad bank of the displayed kind after reducing modulo any prime p|m.

Conversely for any such prime and residue, take k₀=d/p. Rotations with p|s fix the whole two-dimensional block, and reflections in the named residue class have the exact same fixing line in that block. Taking a nonzero vector on the line attains the bad count. This proves the distance formula. Necessity and sufficiency for t lies and e erasures follow by the usual distance argument: erase up to e disputed coordinates and split the remaining disagreements between two transcripts.

## An exact bank budget without any primitive rotation

With rotations fixed, choose reflection phases consecutive. For every prime p simultaneously the largest bucket is then ceil(r/p), which is the lowest possible bucket bound for r phases. Therefore bank optimization reduces to choosing which primes divide each rotation shift, with a precise integer budget for the reflection register. Reflection-only banks have minimum size ceil(p_min (2t+e+1)/(p_min−1)), provided it does not exceed d, with p_min the least prime factor of d.

At d=12 forbid primitive rotations. Available useful rotations are four shifts divisible by 2 but not 3 (count a≤4), and two divisible by 3 but not 2 (count b≤2). The shift 6 improves neither prime's coverage and is never needed. For r consecutive reflection phases the distance is

    min(b+floor(r/2), a+floor(2r/3)).

Thus the minimum numbers of distinct reads at target distances 1,…,8 are respectively **2,4,6,7,9,11,13,14**, and distance 9 is impossible. For example one wrong read plus one erasure needs exactly seven moves: the shift-3 rotation and six consecutive reflections. Reflection-only needs eight; rotations alone cannot do it. This is a same-fiber repair under a constrained move set, not merely a rank count for a single primitive generator.

```js
const best=Array(10).fill(Infinity);
for(let a=0;a<=4;a++)for(let b=0;b<=2;b++)for(let r=0;r<=12;r++){
  const d=Math.min(b+Math.floor(r/2),a+Math.floor(2*r/3));
  for(let i=1;i<=d;i++)best[i]=Math.min(best[i],a+b+r);
}
if(best.slice(1).join()!=="2,4,6,7,9,11,13,14,Infinity")throw Error(best);
```
