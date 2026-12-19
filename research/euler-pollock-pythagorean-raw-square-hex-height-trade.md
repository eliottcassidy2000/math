# A Pythagorean triple pays the square-to-hexagonal Pollock baseline

Use the [square and hexagonal sections](./euler-pollock-square-and-hexagonal-four-term-sections.md) of the same four-index chart, linked there to the rhombic-dodecahedral FCC and truncated-octahedral BCC lattice sections. Write F(v)=(v³−v)/6. The square section at mean m=2h has height 4F(2h)+4h Q_s. The hexagonal section has height 4F(2h)+4h(h²+Q_h). Thus the charts agree in **actual tetrahedral height** when Q_s−Q_h=h².

For any positive Pythagorean triple a<b<c, take h=bk, Q_s=(ck)², Q_h=(ak)² for a positive integer k. This pays the baseline exactly. Every square norm orbit passes the strict-positivity fence for sufficiently large k, since its offsets obey |x|+|y|≤sqrt(2)ck and sqrt(2)c<2b. Every hexagonal orbit, brought to x≥y≥0, passes for large k since x−y≤ak<bk and x+y≤2ak/sqrt(3)<3bk. These are uniform in the orbit at each k. Append any common positive fifth summand. The same four-index packets also agree under O(v)=(2v³+v)/3=4F(v)+v, since each quartet has index sum 8h. Three common positive octahedral addends then give an exact seven-term trade.

## Exactly how many canonical alternatives

The square packets are centrally symmetric about 2h. A hexagonal packet has centered cubic moment 24hxy, so it can coincide with a square packet only at the axis y=0. That axis gives the square offsets (h,ak). The square unordered packet determines its dihedral orbit via its two deviation magnitudes. A canonical hex packet likewise determines its orbit: x≤ak<h implies the two larger indices come from the upper-center pair, and one recovers x+y and x−y separately from the pair spacings.

Consequently the two lists overlap at exactly one packet. For the square shell, unique factorization in the Gaussian integers counts (1+∏(2v_p(ck)+1))/2 orbits, over p≡1 mod 4. For the hexagonal shell the analogous Eisenstein formula uses p≡1 mod 3 and v_p(ak). In either case the split-factor allocations are independent and conjugation fixes precisely the balanced allocation. The inert and ramified contributions are fixed. Thus varying k over powers of a prime split in both charts yields unbounded linear-in-exponent multiplicity for these same-target trades.

For (a,b,c)=(3,4,5) all the fences hold for k≥3 and the common tetrahedral height is (2224k³−16k)/3. At k=13^r, r≥1, the two charts together give exactly 4r+2 different positive packets. At k=13 the five square packets and the extra hex packet are:
```
(39,39,169,169), (25,57,151,183), (19,69,139,189),
(15,81,127,193), (13,91,117,195), (49,55,111,201).
```
The last uses (24,21)=3·(8,7). All six give tetrahedral height 1,628,640 and octahedral height 6,514,976. Equality is not merely a comparison of normalized shell labels. It is also not coverage of all targets: both charts here are fed scales chosen from a Pythagorean identity.