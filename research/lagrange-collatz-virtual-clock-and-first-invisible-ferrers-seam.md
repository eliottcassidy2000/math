# Exact Collatz quotient clock and its first invisible Ferrers seam

This extends the [stationary synchronous quotient](./lagrange-principia-collatz-stationary-synchronous-quotient.md) and [corrected mantissa rotation](./riemann-principia-collatz-stationary-quotient-irrational-mantissa.md) in the direction suggested by the [public Principia inverse-fiber frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction). The archive's [routed Ferrers fork](../05-knowledge/results/squaresum_ferrers_routed_zeckendorf_fork_20261209.md) motivates distinguishing a clock readout from the physical route. Here the distinction is exact: even **zero** clock discrepancy can conceal a change of route.

## Rounding recovers the clock, not the edge

Let U(x)=(3x+1)/2^a(x), a(x)=v₂(3x+1), on positive odd integers prime to 3. In a hypothetical divergent component let n_j be the least member in synchronous phase j. Put P(x)=∏_{i≥0}(1+1/(3U^i(x))) and C(x)=xP(x). For nonrepeating paths use the uniform product bound of [Nikzad, Frinkle and Bagherzadeh](https://hexagonmath.org/2611.00033v1), 1≤P≤4/3, obtained for the infinite product by taking limits along finite prefixes. More generally this argument only needs a uniform bound strictly less than √2.

C(U(x))=3C(x)/2^a(x). Equal-depth mergers consequently give dyadic ratios of corrected heights, so K(j,h)=log₂(3^h C(n_j)/C(n_(j+h))) is an integer. The correction of the raw logarithm has absolute value at most log₂(4/3)<1/2. Thus

    K(j,h) = round(log₂(3^h n_j/n_(j+h))).

The block values add exactly. For any x in phase j, minimality gives C(x)/C(n_j)≥3/4. Since it is a power of two, it is at least one. Applying that comparison at each end shows that K lies between (i) the actual h-step halving budget from n_j and (ii) the least actual h-step inverse budget ending at n_(j+h). In particular 1≤K(j,1)≤4: of the first two positive exponents of the necessary parity, at most one yields a multiple of 3. Define the nonnegative splice charge K(j,1)−a(n_j). A genuine edge has charge zero. The converse is false even in the smallest depth-five rooted control below.

## Exact finite countercontrols

For an odd z>1 prime to 3, let m_h(z) be the least odd 3-free h-step predecessor and E_h its actual halving budget. Compare m_h to m_(h−1), with K=E_h−E_(h−1). For h≤5 everything below is independent of the preprint: all inputs are at least 5 (1 cannot reach z), so both finite product corrections lie in [1,(16/15)^5], with (16/15)^5<√2. Their endpoint identities give the same nearest-integer formula. A smaller budget beats every larger budget, and an available inverse path gives a 4h budget ceiling. Within a fixed budget, compare integer starting values.

For z=11, the minima at depths two and one are 19 and 7. Their respective paths are 19→29→11 and 7→11. The virtual budget is 3, the actual first budget is 1, and the splice charge is 2.

For z=467:

    m_5 = 1967 -> 2951 -> 4427 -> 6641 -> 4981 -> 467   (1,1,1,2,5)
    m_4 = 2947 --------> 4421 ----> 829 ----> 311 -> 467   (1,4,3,1)

Here K=a(1967)=1, but U(1967)=2951=m_4+4. The two intermediate states share a four-step nine-halving tail *budget*, not an intermediate trajectory. The virtual clock is exact and yet the seam is invisible to its charge. This holds in exactly four of the 486 allowed odd endpoint classes mod 1458: 467, 841, 953, 1327. All four jumps are exactly +4. At depths one through four no such zero-charge bad seam exists.

| Depth h | Genuine edge, charge 0 | Bad seam, charge 0 | Charge 1 | Charge 2 |
|---:|---:|---:|---:|---:|
| 2 | 14 | 0 | 0 | 4 |
| 3 | 38 | 0 | 8 | 8 |
| 4 | 110 | 0 | 36 | 16 |
| 5 | 324 | 4 | 122 | 36 |

Rows count residues modulo 2·3^(h+1), restricted to odd endpoints prime to 3. Exactness of the finite reduction: changing z by that modulus preserves integrality and nondivisibility by 3 at each inverse step. For a fixed word of total E, the starting value depends affinely on z with slope 2^E/3^h. Minimal-budget words hence preserve their ordering on a residue, including comparison of the two intermediate states at a zero-charge seam, which have the same slope.

## Reproduce (Python 3)

```python
def minimum(z, h):
    best = None
    def visit(y, r, A, w):
        nonlocal best
        if r == 0:
            row = (y, A, w)
            if best is None or row < best:
                best = row
            return
        for a in range(1, 4*h - A - r + 2):
            u = (y << a) - 1
            if u % 3 == 0 and u % 9 != 0:
                visit(u//3, r-1, A+a, (a,) + w)
    visit(z, h, 0, ())
    return best

def pow2(k):
    from fractions import Fraction
    return Fraction(2**k) if k >= 0 else Fraction(1, 2**(-k))

for h in range(2, 6):
    M = 2 * 3**(h+1)
    counts = [0]*4
    bad = []
    for z in range(5, M+5, 2):
        if z % 3 == 0:
            continue
        n, E, w = minimum(z, h)
        m, F, _ = minimum(z, h-1)
        a = w[0]
        y = (3*n+1) >> a
        K = E-F
        assert m*m*pow2(2*K-1) < 9*n*n < m*m*pow2(2*K+1)
        if K == a:
            counts[int(y != m)] += 1
            if y != m:
                assert y-m == 4
                bad.append(z % M)
        else:
            counts[1+K-a] += 1
    assert counts == {2:[14,0,0,4], 3:[38,0,8,8],
                      4:[110,0,36,16], 5:[324,4,122,36]}[h]
    assert sorted(bad) == ([467,841,953,1327] if h == 5 else [])
```

A scalar clock can detect an unequal budget, but not the named carry in an equal-budget inverse fiber. The next test is whether uniformly bounded additional carry information distinguishes the correct physical seam at arbitrary depth. This result does not exclude a divergent chain or settle Collatz.
