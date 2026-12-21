# An exact divisor test for the minimum marked excursion height

The [paired checkpoint height law](https://github.com/eliottcassidy2000/math/blob/e06c80534211e47e102b428a4942b0926331fed8/research/gilbreath-zero-excursion-paired-checkpoint-unique-crt-height.md) requires, after factoring out the forced primorial P, positive integers m>2C and Q|(2m−C)(2m+C), with gcd(m,Q)=1. Here Q is squarefree and coprime to 6. The minimum M=Pm has a finite exact divisor-and-residue test.

Put A=2m−C and B=2m+C. The exact problem is to minimize (A+B)/4 subject to
```
0<A<B<5A/3,   A+B≡0 mod 4,
and each prime of Q divides exactly one of A,B.
```
Indeed m=(A+B)/4 and C=(B−A)/2 are integers by the congruence, and the strict ratio is precisely m>2C>0. At each prime of Q, the exactly-one rule is equivalent to divisibility of the product with m a unit.

For every ordered divisor split Q=UV, peg A=Ua. The optimal B=Vb for that split and a is the first positive integer b greater than Ua/V in the residue class −Ua V^(−1) mod 4 for which gcd(b,U)=1. Use only a with gcd(a,V)=1. Discard this candidate if Vb≥5Ua/3. Since larger b cannot do better, this is an exact discrete optimization. Any known height upper bound truncates a because A<B implies A<2m.

For example, at Q=5 the first marked frame is m=3,C=1 (A=5,B=7); at Q=35 the tempting split A=5,B=7 still works (m=3,C=1), reaching the product lower bound up to rounding. The test explicitly separates a divisibility solution from a genuine positive-drift frame.

## Upper coefficient 11/5 using the two orientations

For Q>1 choose a split U<V by greedily assigning each prime to the smaller product, so V/U≤p_max. Let k be the unique integer with R=V/(2^k U) in [1,2). In fact R>1: odd coprime U,V cannot have ratio a power of two. If 1<R<5/3 use (A,B)=(4·2^k U,4V), giving m<2V. If 5/3≤R<2, reverse the two banks and take (A,B)=(4V,4·2^(k+1)U). Then B/A=2/R≤6/5 and m≤11V/5. Both choices satisfy A+B≡0 mod 4, and every odd prime of Q divides exactly one bank, since the only extra multiplier is a power of two. Consequently
```
P sqrt(Q)/2 < M ≤ (11/5) P sqrt(Q p_max).
```
The reversal changes which local sign is assigned to each prime; the bound is for the optimization over signs, not for a prescribed sign profile. When Q=1 the minimum is m=3,C=1.

This optimizes the finite marked comparison, not simultaneous prime occurrence.