# Three-report short routes can beat the two-report orbit count

[Euler's odd-orbit formula](https://github.com/eliottcassidy2000/abstract-structures/commit/ccf879621739499272222cd63c52bf9b2e3ae1ac) is exact if every nondirect route may use at most two distinct reports. It is not always the unrestricted short-hop count. In the [odd reflection-clock model](https://github.com/eliottcassidy2000/math/commit/598ae7712b0daf2cf009d0339ef75a9e8971abd9), let m be odd, center the terminals at −δ,+δ, let g=gcd(δ,m)>1, and let O be the number of odd orbits of doubling on the nonzero residues mod g. Consider either cap of three or four hops, but do not limit the number of distinct reports used by a route. Then
  (m+1−O)/2 + ν ≤ optimum ≤ (m+1−O)/2 + floor(O/3),
where ν is the largest number of vertex-disjoint Schur triples of odd orbits: three distinct odd orbits count as a triple if they admit representatives u,w,u+w, all in Z/g. In particular g=31 attains the upper bound and strictly beats the two-report count. This settles the unrestricted count there for every odd multiple m with that terminal gcd.

## Upper bound: charge odd orbits

A two-report route of at most four hops has both labels in the same doubling orbit of residues mod g: two or four hops preserve the residue class, and three hops can pair only a residue with its double or half. The direct route uses label zero. Every nonzero odd orbit contains an odd number of report labels, because each constituent residue contains m/g labels (odd). So for each such orbit at least one label is either unused or is used on a route with three or more distinct reports.

If U labels are unused, and the routes using at least three reports have distinct-label sizes d_i≥3, then O≤U+Σd_i≤3(U+Σ(d_i−2)). Let D be 1 if the direct route is used and 0 otherwise, and let T be the number of routes in the packing. Counting all labels gives m=2T−D+U+Σ(d_i−2) (all remaining routes use exactly two labels). Consequently T≤floor((m+1−ceil(O/3))/2). O is even, since the nonzero quotient has even size, and this rewrites as (m+1−O)/2+floor(O/3). The argument charges distinct reports, not hops, so a repeated report inside one route does not invalidate it.

## Lower bound: match the orbit first, then lift its marked reserve

Inside each even doubling orbit, match neighboring residue classes around the orbit in pairs; inside each odd one do this after leaving one named class unmatched. For each paired residue class c and 2c, choose actual report labels u and 2u to supply the three-hop two-report route. Inside each residue class, the available two-hop labels are an odd step-δ cycle, so after removing the chosen or reserved label the remaining path has a perfect matching. In the zero residue class use the direct route and the matching after removing its label. This is the baseline (m+1−O)/2 and, importantly, the one unused label in each odd orbit can be prescribed in advance at any desired site of that orbit.

For each disjoint Schur triple of odd orbits, choose actual report labels a,b in the first two specified residue classes and take c=a+b mod m in the third. Reserve a,b,c in the baseline construction. The label sequence a,c,b sends −δ through the vertices 2a+δ and 2b−δ to +δ. These two intermediate vertices have distinct nonzero residues mod g, so the resulting three-hop route is simple. Recover one extra route for each chosen Schur triple. This does not prove that disjoint Schur triples explain all possible short-route improvements.

## Exact gain at g=31

The six doubling orbits have size five and the following representatives lie in separate orbits:
  1, 5, 6, 7, 15, 22.
Indeed the first triple is 1+5=6 and the second is 7+15=22; their six orbits partition the 30 nonzero residues. Hence ν=2=O/3. The unrestricted optimum for either cap 3 or 4 is (m−1)/2, versus (m−5)/2 on at most two reports per nondirect route. For example at m=93 it is 46 instead of 44. The full unrestricted packing has 47 there, so these gains are real but still do not attain the longer-hop optimum.

For contrast, whenever O≤2 the parity upper bound gives no possible gain over the two-report formula, independently of the arithmetic of Schur triples. This includes the g=7 and g=23 examples from the exact hop cutoff.

Archive draws: [the Schur-triple inverse](https://github.com/eliottcassidy2000/math/commit/9581dc0c5f88a993cfa3d4589de91173442da9e3) suggested looking for additive relations between reserves rather than only local orbital order; [Mersenne and cyclotomic scale comparisons](https://github.com/eliottcassidy2000/math/commit/58a34125640fcb80a8de6ab8e67004dcacaa6c79) motivated testing the order-five orbit at 31; [Camion–Busch Paley face triangulations](https://github.com/eliottcassidy2000/math/commit/af093952a4685dd06362b8536a220ceb92c7cc20) suggested keeping a directed three-label relation before collapsing to an unsigned count. This is a finite reflection-clock route theorem, not a distribution claim for primes.
