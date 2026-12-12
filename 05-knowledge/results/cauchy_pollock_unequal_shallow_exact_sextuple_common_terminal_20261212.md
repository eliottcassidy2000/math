# A one-digit derivative compatibility test for unequal Pollock sextuple reads

In the mixed unramified profile (1:3),(1:6), assume the shallower raw read e has exact primitive sextuple order six and the deeper read d has order seven or eight, as allowed by the aligned degree cap. The eighteen sextuple parameters may be followed while they remain in one rational disc T=a+3^k Z (k>=1). The first common-disc terminal clearance cannot be deeper-only, even if the exact read is just **one digit** from integral. It cannot be shallower-only either, except possibly at k=1 with six occupied digits. Consequently, if the parameters reach a first integral clearance while still on one common rational chain, the only remaining terminal cases are simultaneous clearance or that one shallow exception. This does not rule out a split earlier on the chain, and Pollock remains open.

Notation follows the [depth ordering result](./cauchy_pollock_unequal_depth_sextuple_deeper_exact_six_closed_20261212.md). The three exact target marks of each read reduce, up to the established unit normalization, to the roots of H_j(Y)=Y^3-Y²+c_j in characteristic three, c_2=2 and c_4=1. In particular their sum is a unit after reduction, the roots are distinct and nonzero, and H_j'(Y)=Y. Each mark has six parameters in the sextuple packet. The exact sextic clears at 6k, and in the following proof w_d is the deeper clearance on the common disc. An overshoot of a required raw depth is impossible by integrality of exact marked values. The parameters are unramified, so all argument differences below have integral valuations.

## Deeper clearance first: the simple terminal case also fails

Let the deeper reader be integral J=G_d/3^{b_d} on this scaled disc. Suppose the exact shallow reader P=G_e/3^{6k} is nonintegral after its target normalization, with relative depth delta=b_e-6k>=1. In the residue field P has degree six. Saturation says an occupied digit of multiplicity r has exactly 3r parameters, r for each of the three shallow marks. All share one exact J label: the integral polynomial J has one output residue, and the three labels have distinct residues. Factoring J minus that mark at the 3r parameters forces its residue derivative to vanish at that digit with multiplicity >=3r-1. Summing at most six occupied digits gives at least 12 roots, so the residue derivative is identically zero. The degree cap eight now forces J's residue to be a pure cube of degree three or six (it cannot be constant).

Write R=J'/3 mod 3. This is defined because the ordinary derivative vanishes in residue, and is nonzero because the coefficient at degree two or five coming from the unit cube or sextic lead is nonzero. Its degree is at most seven. Indeed terms of degree >=10 gain at least 2k coefficient valuation on the common scale since b_d<=8k, while the degree-nine term after differentiation and division gains v_3(9)-1=1 regardless. A cell of size 3r makes R vanish to order >=3r-2 by single-digit factorization. At a simple exact cell, distinct shallow marks and unit divided differences give pairwise distance valuation delta, and hence at least order two if delta>=2. If delta>=2 the total is >=12. Even if delta=1, the lower bound is 12 minus the number of simple cells. A non-simple sextic has at most four simple cells, so the bound is then at least eight, still impossible. Only delta=1 with all six exact cells simple requires a different calculation.

In that case the three J labels occupy two digits each, because each appears six times. So J reduces to L(Z)^3 for a quadratic L, and the six cells are precisely the six distinct roots of H_d(L), since cubing permutes the roots of the reduced mark polynomial. Write Pbar=kappa H_d(L) with kappa nonzero. At each such simple digit z, lift it to an unramified integer z0. Its three parameters are z0+3w_i. Since delta=1 and the three shallow marks all occur there, Taylor expansion of P at z0 gives
```
sum_i w_i = tau/Pbar'(z)   modulo 3,
```
where tau is the same nonzero sum of the normalized shallow marks at every digit. Specifically P(z0+3w)/3 mod 3 is a common translation plus Pbar'(z) w; subtracting that translation three times contributes zero. For J minus the exact deeper mark write locally
```
J(Z)-mark = U(Z) prod_i (Z-z0-3w_i),
```
with U integral and U(z0) reducing to L'(z)^3 (the cubic Hasse coefficient of J). The quadratic Hasse coefficient J_2(z0) divided by 3 reduces to -L'(z)^3 tau/Pbar'(z): the quadratic coefficient of the monic triple factor is -3 sum w_i, and its lower coefficients have valuations >=2 and >=3, respectively. Since R'=2 J_2/3 in residue,
```
R'(z) = tau L'(z)^3 / Pbar'(z).
```
Each occupied digit is a root of R, so R=Pbar Q with deg Q<=1. Using Pbar'=kappa L L' at these digits gives
```
Q(z) = [tau/kappa²] * L'(z)/L(z)^2.
```
On each pair of roots of a given value of L, the two L' values are opposite and nonzero. An affine Q satisfying that pair must be the scalar multiple of L' specified there (two points determine an affine polynomial). The same scalar would then have to equal tau/(kappa² y²) for all three distinct nonzero mark values y. Three distinct elements of a field of characteristic three cannot all have identical square. This contradiction removes the last one-digit-deep sextic. In terms of the raw depth gap g=b_d-b_e, the argument excludes all deeper-terminal common discs with w_d-6k>g, including equality to g+1.

## Shallower clearance first

Now let P be integral at b_e=6k and the deeper reader still nonintegral. Its normalized primitive order at most eight permits at most eight occupied digits. In each one, the integral P has a single exact shallow mark because the target label residues are distinct. The same derivative count gives Pbar=L³ with degree six (the unit sextic term survives). Consequently there are at most six occupied digits, since each of three marks has at most two inverse digits. The first divided derivative P'/3 is nonzero (unit coefficient in degree five) and of degree at most six, by gain (j-6)k for degree j>=7. If k>=2 its degree is at most five. Factoring the equal-mark parameters once more, each occupied cell of size u contributes at least max(0,u-2) roots, hence at least 18-2s overall for s occupied digits. This is >=6, excluding k>=2 and also k=1 if s<=5. At k=1 and s=6 the bound is exactly six and does not rule out the potential degree-six divided derivative.

## Relation to current work

The one-digit mechanism preserves the full pair of inverse digits sharing one target mark, instead of using only the total count of derivative roots. Nemenyi's [near-balanced cycle refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1797057649180069?thread_ts=1796855245.499679) suggested treating the next term as a change of fitted coordinates, not evaluating a frozen leading profile. This is the same continuing Pollock branch with historic [Paley/cyclic packing](https://github.com/eliottcassidy2000/math/commit/05db30c87285319e98db09891af5aeedde713489), [signed tiling legs](https://github.com/eliottcassidy2000/math/commit/655e1169ff6d404b7bd459935447089d01a308db), and [class-group exponent ladder](https://github.com/eliottcassidy2000/math/commit/96f27780cab7b19d2f9e6094c073343b57c06b8d). None of these finite-chart exclusions implies a global pointwise five-tetrahedron representation or its failure.
