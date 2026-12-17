# Prime-period parity clocks: sharp subfield compression

In the periodic Gilbreath auxiliary register model, let (p) be an odd prime and take a binary vector word (w_i) of exact period (p). Require ((1+E)^r w_i\ne0) for every phase (i) and depth (r\ge1), where (E) is circular shift. This is the same exact-period condition as the [nine-phase calculation](https://github.com/eliottcassidy2000/math/blob/a78760b574ad6155e4337c376a45e833d3244902/research/gilbreath-nine-phase-exact-three-parity-registers.md), but now there is no lower nonconstant shift component to supply a safety net.

## The subfield criterion

Suppose 2 has order (p-1=2h) modulo (p). Write (q=2^h), choose ζ of order (p) in the field of size q², and let λ=1+ζ. The least coordinate count is at most (h) if (p<q+1). It is exactly (h) when the relative norm λ^(q+1) generates the multiplicative group of the subfield of size q. At (p=q+1) the minimum is (2h) if the norm generates; this includes (p=3,5).

Proof. The only nontrivial factor of (X^p-1) is the irreducible Φ_p of degree 2h. Consequently every mark word has the form (w_i=c+L(ζ^i)), for an F₂-linear map (L) from the ambient field to the output bits. Exact period is equivalent to (L\ne0), and the condition is precisely ker L disjoint from (H=\langleζ,λ\rangle) (where H contains only nonzero elements). Indeed the constant dies and positive depths and all phases sweep H. Since ζ^q=ζ^(−1), λ^(q−1)=ζ^(−1); hence (H=\langleλ\rangle). Modulo the subfield multiplicative group its image has order exactly (p): the quotient is identified with the norm-one group via x↦x^(q−1). Thus H meets precisely p of the q+1 subfield lines. If a line is missed, quotienting by it gives h output bits. If the norm generates, the order of H is p(q−1): its order is divisible by p and q−1, these are coprime, and its order divides their product by the quotient computation. Then H fills every line it meets, so the restriction of L to any one occupied line must be injective, forcing h bits. When p=q+1 all nonzero elements are occupied and injectivity on the whole ambient field is required.

## Exact examples and a reproducible check

For p = 3, 5, 11, 13, 19, 29, 53, 59, 61, 67 the norm generates. The corresponding sharp dimensions are 2, 4, 5, 6, 9, 14, 26, 29, 30, 33. At p=37 the norm has index 3, so the h=18 upper bound still applies but the filled-line lower bound does not. In particular the p=11 minimum is neither the two bits of the 3-clock nor the ten bits of its irreducible shift module.

These cases can be reproduced by the following Python check, with arithmetic in F₂[X]/Φ_p and λ represented by binary 11:

```python
def check(p):
    assert pow(2, p-1, p) == 1
    assert all(pow(2, j, p) != 1 for j in range(1,p-1))
    h = (p-1)//2
    q = 1 << h
    def mul(a,b):
        r = 0
        while b:
            if b & 1: r ^= a
            b >>= 1
            a <<= 1
            if a >> (p-1): a ^= (1 << p)-1
        return r
    def power(a,k):
        r = 1
        while k:
            if k & 1: r = mul(r,a)
            k >>= 1
            a = mul(a,a)
        return r
    m = q-1
    factors = []
    j = 2
    while j*j <= m:
        if m % j == 0:
            factors.append(j)
            while m % j == 0: m //= j
        j += 1
    if m > 1: factors.append(m)
    order = q-1
    for j in factors:
        while order % j == 0 and power(3,(q+1)*(order//j)) == 1:
            order //= j
    assert power(3,(q+1)*order) == 1
    return order
```

Cross-link: at p=67, the norm-order test pays for the factors 23 and 89 as distinct prime tests because 2^33−1=(2^11−1)(2^22+2^11+1) and 2^11−1=23·89. The mechanism is the marked norm fiber, not equality between the 67-clock and Golay. These are auxiliary parity registers, not a bound on actual prime-gap heights.
