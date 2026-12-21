# All 128 Gilbreath switch words, with no dilation

This sharpens the [all-wheel marginal trade](https://github.com/eliottcassidy2000/math/blob/db8a8fb93ba79b318972996d27b1647d70092a85/research/euclid-gilbreath-seven-switch-marginal-obstruction.md) and the [conditional simultaneous-prime construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797896280551849?thread_ts=1797790792.369579&cid=C0CR5PHT4LR). Nothing here is a counterexample to the Gilbreath leading wall.

## An undilated finite-family transfer

For any finite family of individually admissible integral offset sets H_i, one can place their exact, undilated copies into disjoint intervals so that, assuming Dickson's conjecture for admissible linear forms, infinitely many common translates realize **each entire set as a consecutive-prime block**.

Let N be the sum of the cardinalities of the H_i. At each prime q≤N choose a shift b_i(q) for each H_i separately so that 0 is absent from H_i+b_i(q) modulo q. Individual admissibility is exactly what permits this. CRT fixes each b_i modulo the primorial; choose representatives far enough apart for disjoint intervals. The union U of the shifted designated sites avoids zero at every small prime. At all other primes admissibility follows from |U|=N. For every undesired integer position v in the disjoint windows pick a different prime g_v greater than the layout span and N. Write the common translating variable as t=t_0+Gt', where G is the product of the g_v and CRT sets t_0≡−v mod g_v. The unwanted sites are then composite for large t'. For q dividing G, no designated linear form vanishes mod q, because each v is distinct from every designated site and g_v exceeds their distance. For q not dividing G, invertibility of G transfers admissibility from U to the forms Gt'+t_0+u. Dickson now applies. No site distances inside any window have changed. Equal prescribed residues for all window starts are not required.

## The smallest maximum gap at depth 14

Write the palette in actual prime-gap units, with even 0<A<B, seven consecutive pairs independently ordered (A,B) or (B,A), and tail A. For **every** switch word to be admissible, the pair-total L=A+B must be divisible by 2,3,5,7: the eight common pair boundaries 0,L,...,7L would otherwise hit every residue at any of these primes. For q=3, a word containing both orientations includes 0,A,B modulo 3. Thus A and B are both divisible by 3 and hence by 6. The smallest possible L is 210. At L=210 the only palettes with all 128 words admissible are **(54,156) and (78,132)**, by the exact replay below. Larger L means L≥420 and max(A,B)>210. Thus **(78,132) minimizes the maximum gap** over this precise model, and (54,156) is the other minimum-pair-total palette. This is individual admissibility for every word; do not conflate it with requiring one common residue before placing the windows.

The undilated transfer makes all 128 words of the palette (78,132) occur as consecutive-prime blocks in disjoint windows translated together, conditional on Dickson. Each block has span 1,548. Even- and odd-switch banks agree on any six named gap marginals and have respective depth-14 gap-array apices 0 and 54, as in the Pascal XOR proof. Equivalently the half-gap apices are 0 and 27.

Exact finite replay:

```python
valid = []
for A in range(6, 105, 6):
    B = 210 - A
    good = True
    for mask in range(128):
        H = {210*j for j in range(8)} | {1470 + A}
        H |= {210*j + (B if (mask >> j) & 1 else A)
              for j in range(7)}
        assert len(H) == 16
        if any(len({h % p for h in H}) == p
               for p in (2,3,5,7,11,13)):
            good = False
            break
    if good:
        valid.append((A,B))
assert valid == [(54,156), (78,132)]
```

Every prime greater than 16 is automatic for any one word; in the simultaneous placement it is the total N, not 16, that sets the CRT threshold. This distinction is what lets a short original palette coexist with a much larger simultaneous layout.

## Minimum nonzero contrast

Both gaps are multiples of six, so the smallest possible nonzero apex contrast is six. In that case L=210k, A=105k−3 and B=A+6, with k odd. The first five choices k=1,3,5,7,9 fail at (little-endian mask, prime) respectively (0,11), (0,11), (0,13), (0,11), (1,11). At k=11 all 128 words pass the same replay with 210 replaced by 2310. Thus (1152,1158), span 17,322, achieves the smallest nonzero contrast with the shortest span at that contrast. It yields a conditional all-word apex trade of 0 versus 6 in actual gap units.
