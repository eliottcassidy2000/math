# A one-step phase gate locates every isolated Lonely Runner witness

December 10, 2026. The [ordinary grid census](riemann_lrc_grid_census_interval_tomography_20261210.md) distinguishes the positive-length intervals but retains only the number of isolated witnesses per reduced denominator. A small indexed bank of phase-shifted grid counts recovers the lost numerators. The key is that the gate is **closed** and that reduced numerators at an even denominator are odd. No Fourier inversion is needed.

## Exact local recovery

Let A be any subset of the circle, let d be an even positive integer, and regard
f_d(x)=1 if x/d belongs to A and gcd(x,d)=1, and 0 otherwise, with x modulo d. On the primitive d-grid, count the points of A passing one extra fixed-width phase gate:

    G_d(j) = #{x mod d : gcd(x,d)=1, x/d∈A, ||(x−j)/d||≥1/14}.

Put s=ceil(d/14). The gate admits the consecutive offsets s,s+1,…,d−s, so

    G_d(j+1)−G_d(j) = f_d(j+d−s+1)−f_d(j+s).

For odd x put j=x−s. The entering index is x+(d−2s+1), which is even and therefore not primitive. In particular

    f_d(x) = G_d(x−s)−G_d(x−s+1)      (x odd).

At even x the answer is zero by definition. This is an exact integer formula; adjacent phase gates remove precisely one possible primitive point and add none. Because of the alternating parity, each gate position is used once when evaluating the d/2 candidate numerators. If only the isolated part is of interest, known interval contributions may simply be subtracted before applying the formula.

Ordinary grid counts with the same extra phase gate suffice to produce G_d(j); no primitive-grid instrument is required. For this fixed d and j let H(q;j/d) count A∩(1/q)Z/Z passing the physical gate ||t−j/d||≥1/14. Points have an unambiguous reduced denominator e|q, so divisor Möbius inversion gives G_d(j)=∑_(q|d) μ(d/q)H(q;j/d). Keep the phase j/d fixed as q varies.

## Why this covers all isolated witnesses

For Lonely Runner with thirteen positive integer relative speeds and threshold 1/14, each isolated witness has a tight runner; otherwise continuity would give an interval. Its time t then satisfies v t≡±1/14 mod 1 for some integer speed v. If t=x/d is reduced, the denominator of v t modulo one is d/gcd(d,v), which here equals 14. In particular d is even. Combined with the ordinary grid census, the phase gate therefore recovers the intervals and all isolated times, not just their denominator counts. This is a reconstruction statement, not a guarantee that any witness exists.

A measure-only gate, even with arbitrary phase, still ignores isolated points. The exact discrete inequality matters too: at denominator 14, changing the closed gate to a half-open gate deletes one boundary offset and makes the length even. Then both the entering and leaving indices can be primitive. This can destroy injectivity: at d=98 the half-open window has length 84. Primitive numerator sets consisting of the full residue classes ±1 mod 14 or the full classes ±3 mod 14 both give the constant count 12 on that raster. The closed runner gate has the needed odd length at every even denominator and separates them.
