# Floor staircases, the first factor seam, and two matching switches

The three floor identities already belong to the September [odd-function floor-sum audit](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/04-computation/experiments/collatz_mod6_20260917_floor_sums_odd_functions_audit.py). The new bridge below connects their *marked* boundary to the December [F=U+S nine-clock matching](https://github.com/eliottcassidy2000/math/blob/c75293ee8debf6684e2acea5d4bf824f33b4f726/research/paley-nine-joint-petersen-seams-and-fus-matching-chart.md) and the October [divisor-balance and incidence work](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/05-knowledge/results/unifying_relations_20261028/THEORY.md). In particular it gives an exact distance and two competing routes, not just a coincidence of the numeral three.

## The common boundary bookkeeping

Write A for the cubic floor sum, B for the product-table floor sum, and C for the cube-root floor sum, with modulus n and cube-root upper limit H=(n−1)(n−2). Write Z for the number of 1≤k<n with n dividing k³; W for the number of ordered 1≤i,j<n with n dividing ij. Then
```
A = (n−2)(n−1)(n+1)/4 + Z/2
B = (n−2)(n−1)²/4     + W/2
C = (3n−5)(n−2)(n−1)/4 + Z/2.
```
For A reflect k to n−k; for each row of B reflect j to n−j. The least residues at paired nonzero sites sum to n, and at the zero sites they sum to zero. Summing the unreduced values and subtracting the residues proves the first two formulas, including fixed sites under reflection. For C count the integer rectangle [1,n−1]×[1,H]: A counts pairs with nt≤k³, C those with k³≤nt. The minimum next cube n³ exceeds nH, and floor((n−1)³/n)=H, so neither count is truncated. The intersection is exactly Z, whence A+C=(n−1)H+Z. For primes Z=W=0, giving all three posted identities, including n=2. The cube-root correction has the **same** sign as the forward correction because the boundary is counted twice.

The useful common object is a product table with a height coordinate: the marked cells have ij=nt, and the first slice t=1 is the factor seam. In a three-input product table ijk=nt, the main diagonal i=j=k gives the cubic boundary; its first slice has a diagonal hit exactly when n is a nontrivial perfect cube. In particular, the balanced families below are not interchangeable: the prime has no first factor seam, p³ has a divisor pair and a cubic diagonal hit, and p²qr has five factor pairs and no diagonal hit at height 1. The remaining levels are not being discarded from the floor sums; the matching is the extra information recovered by retaining height 1 separately.

## Factor-seam reflection versus the archived matching

Let F count proper nontrivial divisors, U prime divisors, and S squarefree proper nontrivial divisors. The first product seam contains F ordered cells; its nonsquarefree first endpoints number F−S. Thus F=U+S asks for a matching of prime endpoints to nonsquarefree endpoints, whereas the table has a built-in reflection matching d to n/d. These are two different matchings; the overlap U⊂S is deliberate. For n=p there is nothing to match, and for n=p³ both maps pair p with p².

For n=p²qr, with distinct named primes, here are the two complete pairings on the ten proper divisor labels. In the second row the archive's three marked pairs are extended by keeping the common edge pq—pr:
```
Table reflection: p—pqr   qr—p²    q—p²r   r—p²q   pq—pr
Archive extended: p—p²    qr—pqr   q—p²q   r—p²r   pq—pr
```
The four changed edges form two alternating four-cycles on disjoint labels. One switch converts the p/qr block, exchanging which squarefree shore is used: the natural mixed partners were q,r,qr, whereas the archived partners are q,r,p. The other switch restores the names q and r after complementary reflection. Hence the distance in the graph of four-label switches is exactly **two**, and the two shortest routes are precisely the two orders of these independent switches. Indeed two steps have to insert all four missing target edges, so each first move must insert two of them on the very four vertices of one of the alternating components. The shared pair never has to move. Unlike an unmarked carry count, the first seam exhibits two different errors: a support substitution and a partner permutation.

This is a finite, named matching geometry, not a claim about the asymptotic Pollock or Fermat-prime problems. The arithmetic uses given shape labels, and the switch graph acts on those labels, not on the numerical values of products. Independent integer replay checked the three boundary formulas for all 149 moduli from 2 through 150, and enumerated the two shortest routes on the named ten-label carrier.
