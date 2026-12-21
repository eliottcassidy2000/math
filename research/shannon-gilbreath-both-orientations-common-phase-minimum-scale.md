# Both orientations of every Gilbreath seam: exact common-phase scale repair

Extend [Gauss's all-seam common-wheel theorem](https://github.com/eliottcassidy2000/math/blob/012404fc072e139006b5a4194d18f3d525fed9ee/research/gauss-gilbreath-all-seams-common-phase-exact-wheel.md) and [Fermat's reflected seam comparison](https://github.com/eliottcassidy2000/math/blob/bd4f721dd0ec0fb33605b92bb3933768f60ecad3/research/fermat-gilbreath-reflected-end-pulses-common-wheel.md). The unit-scale obstruction at mod 3 is real; the exact minimum odd curvature scale repairing it is three, at every width.

For odd n>=5 write x_i=s i+e c b_i, e=±1, b_0=0,b_(n−1)=1, and exactly one equal bond in the binary b tape. Require s>c>0 and c odd. All n−1 seam placements in both signs have union of marked half-offsets
    U = s[0,n−2] ∪ (c+s[1,n−1]) ∪ (-c+s[1,n−1]).
The physical third row is c times the previously classified binary dipole stencil.

At odd prime p, if p|s, the surviving starting classes number p−1 for p|c and p−3 otherwise. In particular p=3 forces 3|c, irrespective of s, because three distinct ±c,0 occur at one interior site if 3 does not divide c. If p∤s and p≤n−2, the first interval covers all residues. For p=n prime, three length-(p−1) intervals have a common missing residue only if their origins agree, which would demand 1+c/s=1−c/s=0 mod p, impossible. Hence s is divisible by the entire odd primorial through n, not only n−2.

If p>n and p∤s let t=c/s mod p, and sort the three origins 0,1+t,1−t mod p. If g1,g2,g3 are their successive cyclic gaps (zero gaps allowed), the exact number of common starting residues is
    Σ_(j=1)^3 max(0,g_j−n+1).
Each gap contributes exactly its unoccupied part after its initial interval of length n−1. No prime beyond 3(n−1) can obstruct the union. This is an exact three-interval generalization of the two-interval wheel law.

Sufficiency of scale 3 at every width: take s divisible by every odd prime through 3(n−1); the offsets then occupy at most three residues and at p=3 only one. Thus the minimum positive odd c is exactly 3. This repairs the old orientation obstruction with one additional ternary factor, rather than discarding either orientation.

## Three different sharp drift frontiers

The table distinguishes fixing the least scale c=3, optimizing odd c<s without requiring c|s (curvature scale), and optimizing odd c|s (genuine global odd dilation). Each pair is s;c. All are sharp **local wheel** minima for the listed widths. The second and third minimizations break ties with smallest c. Blank means not computed. The global-dilation restriction matters: e.g. width nine achieves drift 105 at curvature scale 27, but that is not a literal global scale division. A genuine odd dilation at width nine has minimum drift 945 and scale 21.

n | forced odd primorial | c=3 least s | free odd c: s;c | odd c dividing s: s;c
---|---|---|---|---
5 | 15 | 45 | 30;9 | 45;3
7 | 105 | 315 | 105;27 | 315;3
9 | 105 | 1680 | 105;27 | 945;21
11 | 1155 | 20790 | 1155;15 | 1155;15
13 | 15015 | 90090 | 15015;81 | 15015;195
15 | 15015 | 6456450 | 15015;123 | 285285;8151
17 | 255255 | 35480445 | 255255;1929 | 2042040;15
19 | 4849845 | 1270659390 | 4849845;291 | 14549535;357
21 | 4849845 | 1673196525 | 4849845;897 | 53348295;3705
23 | 111546435 | 1673196525 | 111546435;93 | 669278610;440895
25 | 111546435 | 16174233075 | 111546435;6879 | 892371480;4485
27 | 111546435 | 152037790905 | 111546435;31059 | 12939386460;6555
29 | 3234846615 | 34949282828460 | 3234846615;17583 | 100280245065;8151
31 | 100280245065 | 313375765828125 | 100280245065;37701 | 
33 | 100280245065 | 8054509283620800 |  | 
35 | 100280245065 | 40247777197572945 |  | 
37 | 3710369067405 | 129232154617716150 |  | 
39 | 3710369067405 | 591915177323119650 |  | 

For reproducibility: enumerate s as increasing positive multiples of the forced primorial; for fixed-scale test only c=3. For free curvature test c=3,9,15,...<s; for global dilation also require c|s. At each p<=3(n−1), apply the exact three-gap formula above (or the p|s rule). The enumerations stop at the first passing pair; all listed fixed-scale witnesses were also checked by explicit residue-union construction. At n=5 free-scale optimum s=30,c=9; s=15 has just c=3,9 and both fail.

A common phase on a prescribed finite wheel can be chosen for every seam and both signs at any passing pair. Separate fresh CRT guards then make each chosen window consecutive conditional on Dickson; no claim is made about actual prime realization at these large drifts.

The mechanism links [Bott's parity slots](https://github.com/eliottcassidy2000/math/blob/5c7e086411ca395e317cae355ae95fe07c4c63cc/04-computation/bott_periodic_backbone_s199.py), [three-shore permutation obstructions](https://github.com/eliottcassidy2000/math/blob/d77080ae4378a206db0332c57b1ca4a974307147/research/hadamard-gilbreath-three-shore-wheel-crt-permutation-cap.md), and [three-axis trade cost](https://github.com/eliottcassidy2000/math/blob/e1642a6dd7aba3a68e06b068203989611121a0fd/research/mixed_prime_quarter_cost_three_axis_trade_20261214.md): the third translated interval adds a new geometric obstruction, and adding scale can clear exactly the prime-3 local defect without guaranteeing another prime. This is a common-bank local theorem, not a Gilbreath proof.
