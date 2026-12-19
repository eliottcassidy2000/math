# Neutral Smith repair in Hardy's original prime progressions

The unrestricted [neutral-column result](https://github.com/eliottcassidy2000/math/blob/6bb5f0c23b9fe382500d4b3a88877b67442a61b2/research/erdos-all-but-one-smith-denominator-price-neutral-repair.md) allows changing the prime progressions. Here retain the [original exact-denominator progressions](https://github.com/eliottcassidy2000/math/blob/997e5632ed6807e23a08ff63646519c7fd344d31/research/hardy-erdos935-ramification-hypergraph-fractional-covers.md): every p_i≡3 mod 4 and every p_i≡2 mod M, with D=2^aM, M odd, and D+1 primes. A legal equal-price Smith repair exists for some such bank exactly when

```
a≤1 and 2^D≡−1 (mod M).
```

For each such D it exists for arbitrarily large prime banks satisfying those same progressions. For example, all D=3^j (j≥1) and all D=2·5^j (j≥0) qualify. For odd D the least prime of M must be 3; when a=1 and M>1 it must be 5. Merely having 4∤D is not sufficient within these progressions (D=5 and D=6 already fail).

## Proof

The only candidate is C=(r+Σp_i)/D, r=∏p_i. Modulo M its numerator is 2^(D+1)+2, because there are D+1 primes. Thus divisibility by M is equivalent to the displayed congruence. The numerator is always even. If 4|D then D+1≡1 mod 4 and every p_i≡3 mod 4, so its numerator is 3+3≡2 mod 4. This gives the exact integrality condition.

When it is integral, use the same reduced prime progression and narrow-band argument as the sources, choosing the mean strictly between a bank of D lower primes and the one higher prime. Positivity of both old solutions holds for sufficiently large size and small relative spread. For each p_i, the ratio (Σ_{j≠i}p_j)/p_i lies strictly within one of D and is not equal to D by that mean condition. It cannot be an integer; because p_i>D this proves p_i∤C. Also C<r at large size. The original proof still furnishes exact old Smith denominator D, since its progressions were not changed.

For the stated infinite examples, v₃(2^(3^j)+1)=j+1 and v₅(4^(5^j)+1)=j+1 by the binomial lifting identity for odd primes. If ℓ is the least prime divisor of M and the congruence holds, the order of 2 mod ℓ divides 2D but not D. Its odd part divides both M and ℓ−1, hence is 1, so the order is exactly 2^(a+1). Thus ℓ divides 2^(2^a)+1, giving 3 or 5 in the two possible cases. These are exact conditions on the comparison menu, not arithmetic realization of consecutive starts.
