# Independent binary and ternary losses on a fixed Lucas ring

Continue [the weighted Lucas Smith formula](hadamard_weighted_lucas_covariance_smith_20261212.md). The ring length need not change to change its mixed-characteristic closure. Keep m divisible by 3. For activity a=3^k−1 with k≥2, the two local Smith valuations are

    at 2: (0,0)
    at 3: (k+v_3(m/3), k+v_3(m/3)+1).

Conversely choose a≡0 mod 3 and v_2(a+1)=k≥2 (elementary CRT with modulus 2^(k+1)). Then they are

    at 2: (k+v_2(m/3), k+v_2(m/3))
    at 3: (0,0).

The same ring can therefore move an arbitrarily deep precision loss to either prime while leaving the other prime completely clean. With a+1 given both higher valuations, the two behaviors combine by CRT. It is parameter control of a closure test, not a proof of an arithmetic–geometric analogy.

## Exact valuations used

Let λ_± be the roots of λ²−λ−a and r=λ_-/λ_+, in a local splitting field. Away from primes dividing a both roots are units and

    v_p(U_m)=v_p(r^m−1)−v_p(r−1).

At p=3 with 3|1+4a the residue of r is 1. If 3 does not divide m, the geometric sum is a unit. If 3|m, v_3(r³−1)=v_3(r−1)+v_3(U_3)>1/2, because v_3(r−1)≥1/2 and U_3=a+1 is divisible by 3. Ordinary lifting after cubing gives

    v_3(U_m)=v_3(a+1)+v_3(m/3).

When v_3(a+1)≥2, the discriminant 1+4a=4(a+1)−3 has valuation exactly one. If a itself is divisible by 3, the local matrix is a unit, with no loss. This shows exactly why the ternary discriminant factor and return depth can be different.

At p=2 with a odd, the reduction of λ²−λ−a is irreducible over F_2; r has order three in F_4. There is no loss for 3∤m. For m=3s, the odd-s exponent keeps v_2(r³−1) unchanged. For even s, the elementary two-adic lifting formula contributes v_2(r³+1)+v_2(s)−1. Since r−1 is a unit, v_2(r³−1)=v_2(a+1) and v_2(r³+1)=v_2(1+3a). If a≡−1 mod 4 the latter is exactly one. Therefore in the binary control regime the valuation is v_2(a+1)+v_2(s) in both cases. The discriminant is always odd. When a is even the local operator is a unit.

At m=24, a=8,26,80 gives ternary pairs (2,3), (3,4), (4,5) with binary pairs zero. Activities a=15,63 give binary pairs (7,7), (9,9) with ternary pairs zero. Direct recurrence evaluation checks these examples.
