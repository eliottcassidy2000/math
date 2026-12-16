# Fixed-level octavic addresses in every totally real quartic field

Extend the [nearest-address lattice theorem](https://github.com/eliottcassidy2000/math/blob/51e3199f22c46c95b0eaa54218207edb2e78f888/research/octavic-nearest-odd-pole-address-and-golden-trace.md) and [Euler's cubic classification](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9c5344c6cb2ee53d1408570b2f3b61fa2316fffb/sources/octavic-nearest-odd-pole-address-cubic-classification-20261216.md). Fix an odd prime ell, q=ell^n, dyadic units and exact poles at q, as before. The nearest address to the real upper offset has beta=−1+gamma/q. The following completely classifies the eventual winning gamma in a totally real quartic field:

- If the field contains Q(sqrt(5)), the two golden squares (3±sqrt(5))/2 win. In particular, the best *primitive* quartic numerator does **not** win in its own field: it loses to the quadratic subfield.
- In the eight pairwise nonisomorphic fields in the table, the roots of the indicated polynomial lying in that field win.
- In every other totally real quartic field, gamma=2 uniquely wins for all sufficiently large n.

Write f=x⁴−tx³+sx²−ux+N; the code table below instead uses n=N for its constant coefficient. The listed discriminants are **polynomial** discriminants. They are not used as field discriminants.

| t | s | u | N | Disc(f) | leading gap in units a/(4q), bracket |
|---:|---:|---:|---:|---:|---:|
| 6 | 9 | 2 | −1 | 2624 | 7.23–7.24 |
| 5 | 5 | −1 | −1 | 1957 | 7.38–7.40 |
| 6 | 8 | 1 | −1 | 3981 | 7.47–7.49 |
| 7 | 13 | 5 | −1 | 8069 | 7.76–7.78 |
| 6 | 7 | 0 | −1 | 5744 | 7.78–7.80 |
| 7 | 12 | 4 | −1 | 10309 | 7.87–7.89 |
| 5 | 4 | −2 | −1 | 4205 | 7.94–7.96 |
| 6 | 8 | −1 | −1 | 7053 | 7.96–7.98 |

The rational numerator has coefficient 8 in these units; the golden square has coefficient 6. Every displayed winner is a global unit, so its admissibility is independent of ell. By “roots lying in the field” only its actual K-rational conjugates are meant, not all conjugates in a splitting field.

## Exact slope and finite replay

Write a=2/[sqrt(22) sqrt(2+sqrt(11))] as in the [real endpoint proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/608f5155ce3a14f8b14f7edaf93caace56ac57af/sources/gauss-octavic-totally-real-beta-exact-upper-and-stability.md) and k=(1−a)/a. Thus
```
k+1=sqrt(22(2+sqrt(11)))/2,
4.40 < k < 4.41.
```
The lower 97/22 bound quoted in the cubic note is slightly too high (k is about 4.407535). Rerunning its cubic Sturm calculation with the correct lower bound 22/5 and thousandth brackets gives the same eight-polynomial shortlist. At hundredth precision the weaker correct bound also admits the screening candidate x³−4x²+x+1, but its negative root between −0.378 and −0.377 gives cost greater than 6 exactly. Thus the cubic conclusion is unchanged.

A primitive quartic competitor to 2 has sum of absolute conjugates at most 8, since k>1. Elementary symmetric inequalities give |t|≤8, |s|≤24, |u|≤32, |N|≤16. Require N≠0 and f(1) odd. The [exact Sturm replay](https://github.com/eliottcassidy2000/math/blob/effc6e118b8ff22bf08e1db15f30b6956b2f4ddd/04-computation/octavic_nearest_quartic_sturm_replay.mjs) searches this complete coefficient box. It excludes integer roots and both-monic-quadratic factorizations directly. Its Sturm signs come from f,f', the quadratic negative remainder with coefficients (3t²−8s,12u−2ts,tu−16N), its linear negative remainder, and the final constant. Four real roots require the Sturm degrees 4,3,2,1,0 and positive leading signs (all four roots are simple). Evaluate at scaled integer grid coordinates with exact signs. The cost lower bound uses k>22/5 and thousandth root brackets.

There are 28 survivors. Thirteen have all positive roots and trace eight, so tie only at leading order; strict convexity on the positive approach excludes them versus the constant numerator 2. The other fifteen are precisely the eight displayed rows plus these seven:
```
(t,s,u,N)       polynomial disc
(5,6,0,−1)      725
(6,10,3,−1)     725
(7,13,7,1)      725
(7,15,9,−1)     725
(7,14,8,1)      1125
(7,14,6,−1)     1957
(7,13,3,−1)     3981
```
In a mixed-sign row with one negative root −x, use t+(1+k)x to verify the brackets and comparisons from the replay. Every primitive survivor costs strictly more than 6 (the lowest, the first 725 polynomial, is between 6.92 and 6.93).

## Exact field checks and the winner logic

All four rows of discriminant 725 describe the same field: if alpha satisfies the first 725 polynomial, the other three have respective roots 1+3alpha−alpha², 3+5alpha−5alpha²+alpha³, and −2alpha+4alpha²−alpha³. Polynomial reduction also gives
```
(−1−6alpha+8alpha²−2alpha³)² = 5.
```
If beta_15 is a root of the 1125 polynomial, then (5−18beta_15+12beta_15²−2beta_15³)²=5 by the same exact reduction. Both discarded fields therefore contain a better golden numerator of degree two. It is not necessary to identify their maximal orders.

For 1957, taking alpha from the displayed (5,5,−1,−1) row, the extra (7,14,6,−1) row has root 1−2alpha+4alpha²−alpha³ in the same field and costs more. For 3981, taking alpha from (6,8,1,−1), the extra (7,13,3,−1) row has root 2+4alpha−5alpha²+alpha³ and costs more. These identities are exact substitutions modulo the source polynomials. The eight displayed polynomial discriminants have different squareclasses (41,1957,3981,8069,359,61,5,7053 respectively), so the eight fields are distinct. None of their polynomial discriminants is divisible by 25; hence none contains Q(sqrt(5)), since such a quadratic subfield would force the field discriminant, and then every defining polynomial discriminant, to be divisible by 25. Proper nonrational subfields of quartic fields are quadratic and were classified in the earlier theorem. Finally, the eventual-optimizer argument from the lattice theorem turns the strict leading inequalities, and positive-side convexity in the trace-eight ties, into the stated fixed-level winners.

Archive choices: the [golden ramified return](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/golden_quintic_ramified_transport_20261209/README.md) suggests looking for a named subfield rather than comparing top-level traces; the [shared Hermite error lane](https://github.com/eliottcassidy2000/math/blob/965b89aa4c6c0a3ce97db39319bbb6ffe21c517f/research/hermite-near-teichmuller-all-short-jets-and-structured-errors.md) motivates retaining sign and valuation in the finite screen; the [centered comparison factorization](https://github.com/eliottcassidy2000/math/blob/c2748327a33beb7870a913027506ab1356a200a3/research/fermat-centered-rail-comparison-curve-five-elliptic-factors.md) motivates writing the two subfield embeddings explicitly instead of inferring them from a discriminant.
