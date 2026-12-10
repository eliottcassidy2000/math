# Nineteen clocks with four fixed literal seeds

Dec 10, 2026. [Hadamard's two local selector bits](https://github.com/eliottcassidy2000/math/blob/f59ae4d87238642b85d087e9929dda042df330ad/05-knowledge/results/chan_pak_graft_norm_clock_zero_shadow_20261210/ONE_BIT.md) can be frozen into four **fixed** suffix lengths. None needs to grow with any requested prime-power exponent. The only unbounded parameter is then the graft depth.

## Odd seed congruences only matter at the base

For an odd prime p in the prior 17-clock bank, the regular phase tables are computed on \((1,0,4,1)\). Their tests are the base value \(\ell K^j x\bmod p\) and the unit condition for \(\ell((K^P-I)/p)K^jx\bmod p\), where P is the fixed matrix period. Both depend only on \(x\bmod p\). Higher target digits are imposed by changing the time inside this regular phase. There is no need to preserve any *higher* digit of \(2^k\), since the time lift is recomputed for the resulting seed. All the base tables, the overlaps, and regularity are therefore preserved by \(k\equiv0\bmod B\), where
\[
 B=\operatorname{lcm}_{p\text{ old odd}}\operatorname{ord}_p(2)=120041315736843899113560.
\]
The old odd bank and its order replay:
```text
3 2
5 4
37 36
41 20
53 52
509 508
653 652
691 230
1031 515
1283 1282
1579 526
1811 362
1831 305
131 130
433 72
563 562
```
For the two new primes, the only required residues for k are 0 or 1 mod 191 and mod 239, as in the local two-bit tables. These moduli are coprime to B and each other.

## Preserve a bounded dyadic interface, not all dyadic digits

Let s be at least 4 and at least the largest dyadic valuation of the fixed odd base time periods. Those periods are explicitly finite (well below \(2^{128}\), or use the field-order upper bounds in the earlier notes), so \(s<128\). The dyadic proof in the one-bit note uses the finite vector state modulo 128: its first and second differences survive any perturbation divisible by 128, and the higher coefficient estimates on the unit summand are bounds for the matrix itself. Thus each seed congruent to \((1,0,0,1)\bmod128\) gives the same bijective branch structure, possibly a different bijection at deep dyadic digits. Moreover if the two seeds agree mod \(2^{s+1}\), their stable dyadic output agrees mod \(2^{s+1}\) at every depth, and hence any target selects the same time phase modulo \(2^s\). All old time compatibility depends on at most that many dyadic time bits; increasing the odd lifts does not add a factor of 2. Taking \(k\ge128\) in the fixed menu guarantees both congruences. Thus first choose the shared finite dyadic time address, then the odd base witnesses and the two suffix bits as before, then lift the deeper dyadic target **in the actual selected seed**. The deeper dyadic time residue cannot create a new odd overlap. The same original odd lifting and shared-clock CRT finishes.

## Explicit menu

The resulting four suffix lengths (each appended to the same transitive triple) are:
```text
00 5479766022071187150634900440
01 4998280304650706271290411280
10 1664012718744130129512168720
11 1182527001323649250167679560
```
The row 00 uses the first positive multiple of \(191\cdot239\cdot B\) rather than k=0 to preserve the dyadic interface. For the other rows use the least nonnegative solutions. Direct modular exponentiation is unnecessary to store the literal tournaments; the ordered-suffix rule defines each seed. The preceding finite certificates imply full simultaneous coverage at every requested precision, at infinitely many positive strong graft depths, with one of those four seeds.

This removes the dependence of suffix length on the precision, not the size of the resulting Hamilton count. In fact the four-seed subfamily has only \(O(\log X)\) distinct counts up to X, by the [dominant-root estimate](slack_seminar_chan_pak_sink_family_height_census_20261210.md) for each fixed suffix. Thus freezing the menu does not convert local surjectivity into Chan–Pak cofiniteness.
