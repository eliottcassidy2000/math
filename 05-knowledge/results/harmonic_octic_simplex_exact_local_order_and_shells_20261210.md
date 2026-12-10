# Exact octic simplex basis order and its two surviving shells

December 10, 2026. Applying [Euler's even-degree square-cover argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796888660082619) downstairs makes the octic finite check small. For every p≥11 and a≥0 the local additive basis order of X↦binom(X,9p^a−1) is **four at 11 and 13; three at 17, 19, 23, 29, 43, 47; two at every other prime**. The two-sum image has only two nonempty partial classes.

Use the occupied coordinate P=p^a,
    G(u) = 2^8·8! binom(P(u+9)/2−1,9P−1).
The [occupied digit reduction](harmonic_odd_degree_simplex_two_slot_theorem_20261210.md) gives, coefficientwise modulo p², G(u)≡F(u)=H(u²), with
    H(T)=(T−1)(T−9)(T−25)(T−49)
        = T⁴−84T³+1974T²−12916T+11025.
The same product proof applies to even degree (the parity sign cancels after extracting the multiples of P). G is exactly even by falling-factorial reflection. Unoccupied slots vanish modulo p, and 0 is already in the occupied residue image at the regular input 1, so unrestricted finite-field misses give lower bounds on the full local order.

## Why every p≥1901 other than 3229 is good

The monic H'/4 is T³−63T²+987T−3229. Its discriminant is 2^14·3^5·31. The three critical values of H are the roots of
    Z³ +145152 Z² −3567255552 Z −78275778969600,
obtained as Res_T(H'/4,Z−H); its discriminant is 2^62·3^15·31³. All critical points and critical values of H are simple and distinct away from 2,3,31. None of the critical points equals zero except possibly at 3229.

The downstairs quartic H(U)+H(V)=B is smooth at infinity and has at most three ordinary nodes in the affine part, by distinct critical values. Centering H at T=21 gives nonzero quadratic coefficient −672. Comparing the leading three coefficients on a putative line V=αU+β in centered coordinates forces α⁴=−1, β=0, α²=−1, impossible at the primes in view. A conic–conic factorization would need at least four intersections by Bézout, so the downstairs quartic is geometrically integral.

At U=0 choose a simple nonzero root V of H(V)=B−H(0). At most one root is multiple, of multiplicity two, so such a choice is always available. This gives a smooth point of the downstairs curve where U has valuation one and V valuation zero. Interchange U,V to obtain the reverse parity. Thus U,V are independent square classes over the geometric function field. The affine algebra adjoining their square roots is free of rank four over the downstairs domain and injects into its degree-four field extension; the upstairs F(u)+F(v)=B is geometrically integral.

If p≠3229, the upstairs critical inputs are simple, with multiplicity weights at most 1,2,2,2 on the value levels (if H(0) equals a critical value of H the corresponding levels must be merged; see below). There is no need to test whether H(0) collides with another critical value. The total number of nodes is at most 17: at most one of the three equal-sized critical levels merges with the central one, so the largest possible multiplicity pattern is (3,2,2), and sum-of-squares is at most 17. The map c↦B−c is a matching, so Cauchy–Schwarz bounds the number of ordered critical pairs by that sum of squares. Hence we discard at most 42 points. The inequality p+1−42√p>42 holds for p≥1901. Regularity lifts to arbitrary p-depth in every a.

## The exact bounded certificate

The complete replay below also checks the exceptional large prime 3229. In the last column, ordered critical pairs can be restricted to u≤v, since swapping slots does not change the value.
```python
from math import isqrt
THREE = {17,19,23,29,43,47}
FOUR = {11,13}
for p in list(range(11,1901)) + [3229]:
    if any(p % d == 0 for d in range(2,isqrt(p)+1)):
        continue
    D = lambda t: (4*t**3-252*t**2+3948*t-12916) % p
    V = [((u*u-1)*(u*u-9)*(u*u-25)*(u*u-49)) % p for u in range(p)]
    reg_inputs = [bool(2*u*D(u*u) % p) for u in range(p)]
    F, R = set(V), {v for v,r in zip(V,reg_inputs) if r}
    def next_sum(A):
        B = set()
        for x in A:
            B.update((x+y) % p for y in F)
            if len(B) == p:
                break
        return B
    exact = 4 if p in FOUR else 3 if p in THREE else 2
    A, B = F, R
    for k in range(1,exact):
        assert len(A) < p
        A, B = next_sum(A), next_sum(B)
    assert len(B) == p
    missing_regular = set(range(p)) - next_sum(R)
    assert F.isdisjoint(missing_regular)
    partial = {b for b in missing_regular if b in next_sum(F)}
    assert partial == ({6} if p == 11 else {2} if p == 13 else set())
    for b in partial:
        assert [(u,v) for u in range(p) for v in range(u,p)
                if (V[u]+V[v]) % p == b] == [(0,0)]
```
At 11 and 13 only the zero-zero critical pair contributes to the partial class, and its two quadratic coefficients are equal units. By the [exact shell and density law](harmonic_quartic_simplex_critical_shell_density_and_fourier_20261210.md), the two-sum image at 11 within 6 mod 11 is 2G(0) plus zero and all even-valuation shells starting at depth two; at 13 within 2 mod 13 it is the full ball 2G(0)+13² Z_13. All other missing regular pair classes are empty, not partial, just as [Shannon distinguished for the sextic](sextic_simplex_small_prime_exact_two_sum_shells_20261210.md). These are local laws; no assertion about global integer additive bases is implied.
