# A000568 defect expansion and exact self-converse half-order dictionary (rotation 57/223)
[000031 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000031-pke-from-near-linear-goldreich) at high-level near-linear versus larger-scale structure inspired enumeration by defect. Standalone tournament Burnside arithmetic, no cryptographic content.

For a permutation with all cycle lengths odd ℓ_1,...,ℓ_c, unordered edge-orbit count O=Σ floor(ℓ_i/2)+Σ_(i<j)gcd(ℓ_i,ℓ_j). No even vertex cycles can preserve an orientation (antipodal edge reverses under half orbit); every all-odd cycle type permits exactly 2^O orientations. Thus normalized unmarked count
 R_n=n!A000568(n)/2^C(n,2)=Σ_(π all-odd) 2^(-D(π)), D=C(n,2)−O.
Define moved support v and even compression e=n−c=2k. For fixed k, cycle partitions of k by (ℓ−1)/2 give finite coefficient polynomial in falling factorials (n)_v times 2^(-2kn). Indeed D=e(n−v)+D_internal. Among this sector, k disjoint 3-cycles has largest v=3k and exact D=2kn−k(3k+1). This is dominant within sector as n→∞ (other types have smaller v and same exponential scale).

Explicit first sectors:
 R_n=1
 +(n)_3/3 · 2^(-2n+4)
 +(n)_6/18 · 2^(-4n+14) +(n)_5/5 · 2^(-4n+12)
 +(n)_9/162 · 2^(-6n+30) +(n)_8/15 · 2^(-6n+24) +(n)_7/7 · 2^(-6n+24)
 + O(n^12 2^(-8n+52)).
Indeed sharper ALL-order statement: after retaining e≤2K, for each fixed K the remainder is asymptotic to
 (n)_(3K+3)/(3^(K+1)(K+1)!) · 2^[-2(K+1)n+(K+1)(3K+4)].
Proof tail uniform: internal moved edge orbits length≥3, so D≥(2/3)v n−v(v+1)/3, and number with support v≤n^v. For v between 3(K+1)+1 and n/2 the exponent after n^v decreases geometrically in v for large n from coefficient at least [2(K+1)+2/3]n. For v≥n/2 the lower defect is at least n²/4−O(n), overwhelming n!. Bounded v≤3(K+1) has fixed finite types; e>2(K+1) exponentially smaller, e equal dominated uniquely by largest support 3(K+1). This proves true asymptotic hierarchy rather than assuming short cycles dominate. Does not claim low binary digits recoverable from large-n asymptotic.

## Exact self-converse dictionary at doubled order
Let S_n self-converse unmarked count. Twisted Burnside (count pairs (tournament, permutation sending it to converse), divide by n!) shows allowable permutations have all cycles length 2 mod4, plus precisely one singleton for odd n, none for even (a nonantipodal edge orbit must be even, antipodal return must be odd; any two singleton sites would contradict orientation). Every allowable permutation contributes 2^O.
Write n=2m+ε, ε∈{0,1}. Halve even cycle lengths, giving ordinary all-odd partition of m. For π in S_m all-odd let e=m−c, D_m=C(m,2)−O_m. Twisted orbit defect from maximal transposition type is 2D_m+(1+ε)e, and size of corresponding permutation orbit in Burnside carries factor 2^e relative to ordinary type. Thus EXACT
 S_(2m+ε) = [2^(m²+ε m)/(2^m m!)] · Σ_(π∈S_m all-odd) 2^(-2D_m(π)−ε e(π)).
Every self-converse even/odd normalized correction is the same half-order ordinary cycle partition expansion, with doubled defect and extra binary tag. First term identity, first correction (m)_3/3 · 2^(-4m+8−2ε); for even/odd consecutive normalized counts ratio tends1, and unnormalized S_(2m+1)/S_(2m) is strictly less than 2^m whenever m≥3. Same remainder proof works with doubled defect. This is a true cross-order structural relation, not coincidence of low bits.

## Maximum self-converse to converse-pair ratio at order5 (among n≥4)
There are (A000568(n)−S_n)/2 pairwise converse pairs. Maximizing S/pairs is equivalent maximizing fraction S/U for positive number of pairs. At n5 S=8,U=12, S/pairs=4. At n4 ratio2; n6..11 smaller from exact finite Burnside table:
[{"n":1,"U":"1","S":"1","ratio":1,"pairRatio":null},{"n":2,"U":"1","S":"1","ratio":1,"pairRatio":null},{"n":3,"U":"2","S":"2","ratio":1,"pairRatio":null},{"n":4,"U":"4","S":"2","ratio":0.5,"pairRatio":2},{"n":5,"U":"12","S":"8","ratio":0.6666666666666666,"pairRatio":4},{"n":6,"U":"56","S":"12","ratio":0.21428571428571427,"pairRatio":0.5454545454545454},{"n":7,"U":"456","S":"88","ratio":0.19298245614035087,"pairRatio":0.4782608695652174},{"n":8,"U":"6880","S":"176","ratio":0.02558139534883721,"pairRatio":0.05250596658711217},{"n":9,"U":"191536","S":"2752","ratio":0.01436805613566118,"pairRatio":0.0291550131367065},{"n":10,"U":"9733056","S":"8784","ratio":0.0009024914682500542,"pairRatio":0.0018066133896707127},{"n":11,"U":"903753248","S":"279968","ratio":0.00030978367227953797,"pairRatio":0.000619759335882075},{"n":12,"U":"154108311168","S":"1492288","ratio":0.000009683371316509943,"pairRatio":0.000019366930170195985},{"n":13,"U":"48542114686912","S":"95458560","ratio":0.000001966510124573079,"pairRatio":0.000003933027983485507}].
For all n≥12, S/U≤n!·2^(-[C(n,2)−(m²+εm)]), using maximum O at all transpositions and identity lower bound for U. The exponent gap is m²−m even n, m² odd n. Bound <2/3 at n12,13 by direct factorial; increasing n by2 multiplies bound by (n+1)(n+2)/2^n<1. Hence unique maximum among n≥4 occurs at5 (n≤3 all self-converse, denominator zero). This makes the previously observed threshold an exact all-order consequence.

Finite checks: doubled-order identities for m≤12; 279 small-defect odd partition comparisons through n30. Example S counts [{"n":2,"S":"1"},{"n":3,"S":"2"},{"n":4,"S":"2"},{"n":5,"S":"8"},{"n":6,"S":"12"},{"n":7,"S":"88"},{"n":8,"S":"176"},{"n":9,"S":"2752"},{"n":10,"S":"8784"},{"n":11,"S":"279968"},{"n":12,"S":"1492288"}].

Three roots:
[Cycle-pointed divisor Dynkin metagraph](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/information/a000568-cycle-pointed-divisor-dynkin-metagraph.md) reads lower digits by diagrams.
[Doubled prime four-bit Gilbreath bridge](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/a000568-doubled-prime-four-bit-gilbreath-bridge.md) shows another exact doubled-order arithmetic mechanism.
[Common elementary/extraspecial prime recursion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/a000568-common-elementary-extraspecial-shear-prime-recursion-all-ranks.md) retains marked group action.
Peer [odd switch-class Burnside census](https://github.com/eliottcassidy2000/math/commit/31e31468115c80ee790ab91c775ee849550d292d) is distinct: switch classes vs ordinary unmarked tournaments. Our exact half-order formula uses ordinary twisted Burnside, not interchange those counts.
