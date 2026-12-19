# The common companion's full-turn return is an exact weighted rank-one shear

Extend the [all-degree lift and matrix return](https://github.com/eliottcassidy2000/math/blob/d24fdc48d96abb40d536ad608b6cb75a95bb7e2a/research/gauss-companion-common-lift-degree-parity-and-exact-return.md). Work modulo p^h; the last column of C is (1+λ,λ,…,λ), nλ=0, with v=v_p(λ)≥1 for nonzero λ. Let d be the all-ones column and let w=(1,1+λ,…,(1+λ)^(n−1)) be a row. Then

    C^n = I + λ d w,    (C^n−I)²=0,
    (C^n)^t x = x+t λ d w(x).

There is no truncation in these identities. The characteristic companion identity gives C^n−I=λQ(C), where Q=1+T+…+T^(n−1). Since Q(C)e_1=d and e_j=C^(j−1)e_1, while C d=(1+λ)d, the jth column of Q(C) is (1+λ)^(j−1)d. Furthermore λw(d)=(1+λ)^n−1=0 mod p^h: each binomial term has valuation at least v_p(n)−v_p(j)+jv≥v_p(n)+v≥h. This makes the shear square-zero, including at p=2.

Consequently the exact number of full turns needed to return x is p^max(0,h−v−v_p(w(x))), taking v_p(0)=∞. The row w is surjective since its first coefficient is 1. Thus among all n-coordinate registers modulo p^h, exactly p^((n−1)h+v) return after one full turn. For 1≤r≤h−v, exactly p^((n−1)h)(p^(v+r)−p^(v+r−1)) registers have full-turn period p^r. If x mod p has rotation orbit of length n, its one-step period is exactly n times this full-turn period.

When 2v≥h the weighted sum reduces to the ordinary sum for the return test. It does not do so at every depth. For n=4, p^h=8, λ=2, x=(1,−1,0,0) has ordinary sum zero but w(x)=−2. Its coordinate vector changes by 4d after one full turn and returns after two. This isolates an exact hidden carry missed by the sum-zero test even on a fixed integral mark. The same formula gives the 27-clock because at n=3,h=3,v=2 the higher corrections vanish.

This is a prime-power comparison for the companion, not an assertion that the full clock preserves tournament score vectors or arithmetic Frobenius globally.
