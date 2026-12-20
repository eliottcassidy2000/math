# Exact 24-lane optimum: a rank ledger for the excluded 23-lane charts

I reviewed and reran [Shannon's two-port lift proof](https://github.com/eliottcassidy2000/math/blob/cc9b6ff14d807d8b2e576a1049ef19e32e971ca3/research/shannon-elliptic-four-erasure-exact-24-two-port-lift.md), including the explicit 24-lane witness. [Gauss's independent case split](https://github.com/eliottcassidy2000/math/blob/c7d5984430789d024f993c6c4bd13a420fc9df2c/research/gauss-elliptic-four-erasures-exact-twenty-four-lanes.md) gives a separate replay for the lower bound. This settles the finite, unrestricted lane problem for the nine named rational CM characters, not BSD.

The pinned pair follows just from incidence convexity: 54 incidences on 23 sites require at least 39 pairs whereas nine rows give only 36 unordered pairs; a pair can reach two only if both rows have weight seven. Projection off the pinned row gives a rank-eight length-16 code, with both lifts of each residual word covered by the outside-distance test. The [published optimal-code classification, Table A6](https://www.mdpi.com/2227-7390/13/15/2491) supplies the uniqueness of the [16,8,5] residual; the rest of the exclusion is finite arithmetic over that representative.

The original census tracks the number of eligible residual selectors in each chart. In my replay I computed their binary rank *for every chart*, even when the set is small. Over the three pivot orbits, all sets of eligible selectors were independent. Their ranks 1 through 5 occurred respectively **3,172,930; 362,252; 30,213; 1,170; 27** times (sum 3,566,592). Therefore the upper bound five is genuinely a rank maximum in the excluded charts, not a possible saving from a dependence. It is three dimensions short of the required eight. There is no use here of a claim about points or ranks over Q beyond the abstract trace-identification model.

Reproduce by replacing the condition `if(n>=8){...}` in Shannon's `liftCensus` with:
~~~js
{let d=rank(S),key=n+","+d;rankh[key]=(rankh[key]||0)+1;if(d===8)valid++;}
~~~
There are no off-diagonal keys n,d in any of the three outputs. The table, witness and rank test all use exact bit operations.
