# 000074 — Gilbreath cap12/14/16: exact top-shelf extinction by named de Bruijn wheel and Pascal parity

Source: [000074](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000074-pke-from-3sat-refutation), opening finite-refutation motif only. This is independent prime-gap arithmetic and cellular automata, not cryptography.

Extend Riemann's [cap-ten five-cycle wheel](https://github.com/eliottcassidy2000/math/commit/2857c7852525243c2f487d029a15a2e68da41f04). Let x_i be half-gaps between consecutive primes, 1≤x_i≤M, and D(x)_i=|x_{i+1}−x_i|.

## Theorems
* M=6 (gaps≤12), primes >29: every depth≥28 cone has output≤3.
* M=7 (gaps≤14), primes >53: every depth≥51 cone has output≤3.
* M=8 (gaps≤16), primes >31: every depth≥34 cone has output≤5.

These are exact top-shelf bounds for bounded gaps; they do NOT show binary reset or Gilbreath's conjecture. The respective preceding depths27,50,33 attain the discarded shelf4,4,6 at the level of abstract fully admissible prime tuples (not asserted actual primes or consecutive primes).

## Initial shelf restriction

For M6 D x≤5. For M7 the only pair giving difference6 is 1,7, both same nonzero residue mod3, impossible for two successive gaps between primes above3; hence D x≤5. If D³x=5, the preceding maximum-cone principle on the three first-row inputs forces each to be 0 or5. In either case M6/M7 the four initial gaps are then congruent mod5. If the common residue is nonzero the five prime endpoints cover every residue mod5, impossible; if zero, all four half-gaps equal5 and the output is zero. Thus D³≤4 for both caps.

For M8, D x≤7. D²x=7 would require first-row values 0 and7, so original gaps all congruent mod7, with the only nonconstant pair {1,8}. Both gap types are nonzero mod3; neither can repeat successively, so such a word alternates and its first differences are constant7, contradiction. Therefore D²≤6 and D³≤6. All subsequent rows retain their respective bound.

Maximum-cone endpoint lemma: for inputs in [0,H], an output equal H at depth r forces every input to lie in {0,H} (induct along its full support cone); on such tapes D/H is XOR, so the apex is H iff the Pascal XOR is odd. Accordingly an apex H at depth t≥3 implies **every contiguous four-gap window** in the cone has D³ in {0,H}. This is a finite language of raw gap words, not an independence approximation.

## Named wheel automata

Use W=3·5·7·11=1155. State (r,a,b,c) tracks first prime modW and three successive half-gaps with all four prime residues units. Add arc to (r+2a,b,c,d) if the next prime is a unit and D³(a,b,c,d)∈{0,H}; mark it if D³=H. Kahn topological traversal confirms the whole state graph is acyclic in each of the three cases:
```
M     H    states   arcs     marked   maximum path arcs
6     4     5537    3552      422          32
7     4     8450    6064      888         100
8     6    11940    8550      234          56
```
State graph uses real modular residues for all prime endpoints. Then DFS paths, pruning immediately whenever prefix cumulative gaps cover every residue at any additional prime q≥13 up to maximum possible prime-position count. This is exact: a local obstruction persists under extension; every prime exceeding number of endpoint positions cannot obstruct a tuple. Pascal parity on the sequence of marked edges determines the high apex at every depth. No floating arithmetic.

For clarity, the resulting largest depths of admitted path/high apex are:
M6: 27/27; M7: 51/50; M8: 38/33. The disappearance of high at depth t alone suffices to lower every later row (absolute difference ≤ prior maximum). At the first high-free depths, only primes ≤29,53,31 respectively are necessary for pruning, as there are 30,53,36 endpoints. Thus the stated prime-start qualifications suffice, not the full wheel's maximum-path prime bound.

Complete named path and high counts:
M6 {"2":5537,"3":3552,"4":2763,"5":2394,"6":2225,"7":1960,"8":1752,"9":1550,"10":1422,"11":1368,"12":1322,"13":1218,"14":1059,"15":912,"16":787,"17":656,"18":529,"19":410,"20":329,"21":266,"22":206,"23":110,"24":60,"25":34,"26":20,"27":10}; high {"3":422,"4":344,"5":356,"6":396,"7":520,"8":332,"9":124,"10":176,"11":190,"12":264,"13":150,"14":198,"15":282,"16":170,"17":100,"18":96,"19":128,"20":76,"21":72,"22":70,"23":42,"24":34,"25":24,"26":12,"27":10}
[{"M":7,"hist":{"2":8450,"3":6064,"4":5165,"5":4754,"6":4587,"7":4566,"8":4652,"9":4672,"10":4888,"11":5130,"12":5759,"13":6300,"14":6959,"15":7468,"16":8202,"17":8742,"18":9476,"19":10020,"20":10709,"21":11162,"22":11738,"23":12140,"24":12635,"25":13438,"26":14213,"27":15084,"28":15936,"29":16278,"30":16240,"31":15370,"32":14099,"33":12486,"34":11159,"35":9704,"36":7856,"37":6116,"38":4142,"39":2928,"40":2154,"41":1478,"42":824,"43":418,"44":206,"45":114,"46":54,"47":26,"48":18,"49":12,"50":6,"51":2},"high":{"3":888,"4":842,"5":844,"6":1230,"7":1352,"8":1448,"9":978,"10":1428,"11":1746,"12":2254,"13":1978,"14":2826,"15":3320,"16":3616,"17":2374,"18":3458,"19":3976,"20":4814,"21":4216,"22":5430,"23":5978,"24":6160,"25":6048,"26":7372,"27":7378,"28":7892,"29":8100,"30":8094,"31":7694,"32":7088,"33":3380,"34":4654,"35":4166,"36":4338,"37":2080,"38":2000,"39":1306,"40":1260,"41":448,"42":254,"43":124,"44":118,"45":56,"46":22,"47":10,"48":10,"49":4,"50":6}},{"M":8,"hist":{"2":11940,"3":8550,"4":6663,"5":5660,"6":5124,"7":4882,"8":4789,"9":4778,"10":4772,"11":4850,"12":4963,"13":5040,"14":5129,"15":5348,"16":5562,"17":5530,"18":5491,"19":5184,"20":4725,"21":4352,"22":4056,"23":3628,"24":3326,"25":2970,"26":2640,"27":2204,"28":1842,"29":1534,"30":1322,"31":1202,"32":1036,"33":826,"34":558,"35":278,"36":124,"37":32,"38":16},"high":{"3":234,"4":242,"5":294,"6":326,"7":466,"8":436,"9":368,"10":380,"11":620,"12":534,"13":694,"14":594,"15":918,"16":572,"17":384,"18":396,"19":608,"20":468,"21":566,"22":520,"23":694,"24":416,"25":308,"26":202,"27":270,"28":132,"29":122,"30":72,"31":64,"32":12,"33":2}}]

DFS pseudocode:
```
dfs(state, word, endpoint_prefix, marks):
    if any prime q≥13 has all q residues in endpoint_prefix:
        return
    t=length(word)−1
    if t≥3:
        high= XOR marks[j] over j submask of (t−3)
        count(t,high)
    for valid marked outgoing arc:
        append new gap, cumulative endpoint, marker; dfs
```
Record at each depth is a count of **named wheel paths**, not just gap words.

## Sharp admissible witnesses
M6: [3,4,3,2,1,2,3,4,5,6,1,6,5,4,3,2,1,2,3,4,5,4,5,6,1,2,1,2]
M7: [6,7,2,1,2,3,4,3,2,7,6,5,4,5,6,7,6,5,6,1,2,1,6,5,6,7,6,5,4,5,6,1,6,5,4,5,6,7,6,5,4,3,2,1,2,7,6,5,4,3,2]
M8: [5,6,7,8,7,6,5,4,5,6,7,8,1,8,7,6,5,4,5,6,7,8,7,8,7,6,5,4,5,6,7,8,1,8]
Exact difference and occupied residue counts:
[{"M":6,"t":27,"value":4,"residueCounts":[[2,1],[3,2],[5,4],[7,6],[11,10],[13,12],[17,15],[19,15],[23,19],[29,22]]},{"M":7,"t":50,"value":4,"residueCounts":[[2,1],[3,2],[5,4],[7,6],[11,10],[13,12],[17,16],[19,18],[23,22],[29,26],[31,28],[37,32],[41,33],[43,35],[47,33]]},{"M":8,"t":33,"value":6,"residueCounts":[[2,1],[3,2],[5,4],[7,6],[11,10],[13,12],[17,16],[19,18],[23,21],[29,25],[31,22]]}]
Every listed count is strictly below its modulus; larger primes have more residues than tuple positions. This establishes local admissibility, not existence of an actual sequence of consecutive primes. At M6 and M7 the 4-shelf extinction depths are not monotone in the M8 case, because the highest shelved value is different.

The M9 (gaps≤18) test is a useful next barrier: D⁴≤7 (initial endpoints1/9, at most one1 mod3, binomial support at endpoints at depth4 forces four successive 9s, impossible mod5). However the W1155 four-window state graph has 69,818 states,64,075 arcs,452 marked arcs; Kahn visits only56,440, and the high-connected subgraph still has cycles. Thus the simple acyclic proof does not extend without a stronger wheel or analysis of cycles/repeated marks. We make no M9 top-shelf claim here.

## Archive bridges
* [Pascal tower and Kummer connection](https://github.com/eliottcassidy2000/math/commit/37bf82ebfd01b523826de064c4ad3edd3af6c8bb): the actual marked edge word is read by the Pascal submask, not just count.
* [March odd-hook Young staircase](https://github.com/eliottcassidy2000/math/commit/83ad66be0d84e132a8e54696b25556fa5bc820a5): four-input local staircase becomes a state transition with exact boundary shift.
* [Odd-modulus Collatz multiplication-table tournament selection](https://github.com/eliottcassidy2000/math/commit/fe6348f4965f3ecd8fe361fe92b503d634106cf8): keep signed modular coordinate and shape simultaneously; here a literal 3·5·7·11 product coordinate attaches to a triangular update.
* [Riemann cap10 wheel](https://github.com/eliottcassidy2000/math/commit/2857c7852525243c2f487d029a15a2e68da41f04): direct transfer of maximum-cone endpoint to a more general de Bruijn rule; C5 is replaced by three-gap memory.

Session109/223. Independent finite bounded-gap theorem; no unrestricted Gilbreath theorem or cryptographic claim.
