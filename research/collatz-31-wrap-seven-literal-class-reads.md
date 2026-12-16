# Seven physical class reads at 31 wraps on both signed Collatz rails

There is a seven-product, one-error class discriminator on each actual distance-12 merger progression with every product strictly below 32 times the minimum order. The class audit must use the *raw* table parities, not just the locations where the two rivals differ. Its geometry is built from five edges of one Petersen pentagon, one edge of the other and the complementary triple of that other pentagon. It is **not** a fifteen-edge Petersen bank and does not contradict [Euler's exclusion through 32 wraps](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md).

## Exact literal certificate

Ten candidate scales, indexed 0 through 9, use the known merger progression: each smaller order m_i is r modulo 1536 and its rival is m_i+12. The chosen hidden state for vertex i is the table of order m_i+12*f_i, with f given by bitmask 331. Its class is the rim membership (mask 820 or 203). Choosing the history per vertex here is part of the finite promise. This is not a classifier for arbitrary independent choices of the rival flags, nor does its class decision identify a hidden vertex. Each of the seven distinct products is read at the single literal cell (37,P/37) in the candidate table, and the answer is its residue modulo two.

For each rail the seven pair-contrast support masks (comparison of m_i to m_i+12, independent of f) are 36,260,48,768,528,3,200. The first five are a rim with vertex mask 820; 3 and 200 partition mask 203. Nevertheless the raw receipt masks are *not* these support masks or their complements. Using the actual raw words gives minimum opposite-class distance three, so the precomputed class decoder can correct one wrong report. The class-only promise here is the marked graph game; it does not equate rim membership with a sign or a true stopping-time predicate of an arbitrary trajectory.

```python
certificates = [
    (297, 15715113, [15715113,41906985,22263081,49390377,76829481,28811049,18521385,26940201,16962345,21951273],
     [489787870,356209323,230488466,373171677,307317930,125720968,296342287], [43,823,274,118,135,789,33]),
    (1227, 15637707, [15637707,41700555,22153419,49147083,76451019,28669131,18430155,26807499,16878795,21843147],
     [487375248,354454709,229353084,371333517,305804112,125101699,294882526], [43,823,274,118,135,234,990]),
]
# Same slopes on both rails, written over denominator 252.
s = [7854,5712,3696,5984,4928,2016,4752]
a = [252, 672, 357, 792, 1232, 462, 297, 432, 272, 352]
D = 252*1536*37
for r,M,m,p,w in certificates:
    assert all(x % 1536 == r for x in m)
    assert len(set(p)) == 7
    assert all(x < 32*M and x%37 == 0 and max(37,x//37)<min(m) for x in p)
    F = [(331>>i)&1 for i in range(10)]
    for j,P in enumerate(p):
        dif = sum((((P%x)^(P%(x+12)))&1)<<i for i,x in enumerate(m))
        assert dif == [36,260,48,768,528,3,200][j]
        got = sum(((P%(x+12*F[i]))&1)<<i for i,x in enumerate(m))
        assert got == w[j]
        for i,x in enumerate(m):
            for h in (0,1):
                q = P//(x+12*h)
                assert q*a[i] <= s[j] <= (q+1)*a[i]
    A = [i for i in range(10) if 820>>i&1]
    B = [i for i in range(10) if 203>>i&1]
    assert min(sum(((x>>i)^(x>>j))&1 for x in w) for i in A for j in B)==3
```

The same bank persists for **infinitely many orders** on each rail. For any integer t≥0 replace each m_i by m_i+a_i(D/252)t and each P_j by P_j+s_j(D/252)t. The root order M increases by Dt. The assertions on q's show that its lower and upper affine floor inequalities remain valid (the initial upper inequality is strict). The product increments are multiples of 74, preserving cell divisibility and product parity. The slope of each product is strictly less than 32 times the root slope, and P/37 remains below the minimum table order. These checks also keep the physical products distinct: their positive slopes are distinct and in the same order as their base values.

## How the support sweep found it

Starting with the shared rooted alignment, enumerate its six complementary pentagon decompositions. For each rational product slope split the offsets at all half-open strip endpoints, not just the two struck scales. Keep the pair-contrast mask and **the raw smaller-order quotient parity mask**, which are different invariants. For a promised flag mask f, the row is lower XOR (f AND contrast), up to a row complement for the product parity. The first test was to demand that this row be exactly the desired incidence or its complement; that needlessly rejects the displayed example. Instead require the 25 opposite-class distances jointly and solve over the 10 flag bits. The small certificate above is sufficient to check the positive result without replaying the entire search. No claim that 31 is globally optimal, whether or not pair supports of a missing full Petersen template are imposed. [Prior fixed class construction](https://github.com/eliottcassidy2000/math/blob/832f832c11557ed1f3db4662c7e53db3e290982c/research/collatz-petersen-one-triple-seven-read-class-test.md).