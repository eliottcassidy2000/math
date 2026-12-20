# Sharp strict self-dual period-120 wheel: exactly 29 uncovered signed cells

The [November wheel atlas](https://github.com/eliottcassidy2000/math/blob/a196f904e82af2ff5aecc3a862e33f25376f7/05-knowledge/results/two_three_wheels_synthesis_20261116/WHEELS.md) left strict self-dual coverage of period120 unresolved after 2×10^8 search nodes. The [two-sheet capacity lemma](https://github.com/eliottcassidy2000/math/blob/3976441fe20e8874c483f2f66614af68ec9b3a28/research/shannon-riesel-nested-wheel-exact-max-factorial-covers.md) extends to composite odd axis: a pure dyadic guard above order2 only contributes to one initially uncovered parity half, and the even mixed guards cannot fill both. The initial bound was 14 holes. We now give the exact optimum by a short CRT proof, no exhaustive tree search.

Here "strict self-dual" means all selected guard primes are of even doubling order and serve both signs of the same coefficient; the two phases for a guard of order d differ by d/2. Odd-order primes can serve at most one sign and are not allowed in this model.

**Theorem.** On both 120-phase sheets together, at most **211 of 240 signed cells** can be covered. Equivalently at least 29 holes remain. An explicit phase placement attains 211 (109 on first sheet and 102 on second). This uses every even-order guard in W(120). It proves the old period-120 nonexistence question in the strict model; different sign-specific subwheels are not excluded.

## Bound by CRT fibers

Write a phase as a dyadic row modulo 8 and odd column modulo 15. The order-two guard covers complementary halves on the two signs, 8 signed cells per odd column (120 total). Higher pure dyadic guards 5 and 17 cover at most three additional signed rows per column, because the sign flip preserves parity and at most one of the two sheets can use each such guard outside the order-two guard.

Only two mixed even guards have dyadic order two: p=11 (odd part5), p=331 (odd part15). If effective, they fill the uncovered halves on both signs in respectively one mod5 column-class (three columns) and one singleton column. Let C be the union of these entirely filled columns. Then |C|≤4, and the pure dyadic guards plus those two mixed guards cover at most
[
120+3(15-|C|)+8|C|=165+5|C|.
]

All other mixed even guards can contribute useful cells to at most one sign:
 
| prime | order | odd part | possible rows | capacity |
|---:|---:|---:|---:|---:|
| 13 | 12 | 3 | 2 | 10 |
| 241 | 24 | 3 | 1 | 5 |
| 41 | 20 | 5 | 2 | 6 |
| 61681 | 40 | 5 | 1 | 3 |
| 61 | 60 | 15 | 2 | 2 |
| 1321 | 60 | 15 | 2 | 2 |
| 4562284561 | 120 | 15 | 1 | 1 |

Total capacity 29. If |C|≤3 then coverage ≤165+15+29=209. If |C|=4 then C includes an entire mod5 class, which meets *every* mod3 class in one column (CRT); hence guard13 loses at least two potential cells and guard241 at least one. So coverage ≤165+20+29−3=211. This argument allows arbitrary dyadic placement, not just the ordinary nested cover. It isolates the actual 3×5 grid intersection rather than bounding total guard mass.

## Construction and certificate

Let the first sign's pure dyadic phases be 0 mod2, 1 mod4, 3 mod8. Put the order-two mixed guards on the first sign's uncovered odd parity, columns 0 mod5 (prime11) and 14 mod15 (331). Then the second sheet's even half is the preferred place for all other mixed guards. Rows 0,4 of the second sheet go to guard13 in odd-axis row 0 mod3, row0 to guard241 in row1 mod3. Rows2,6 go to guard41 in column1 mod5, row2 to guard61681 in column2 mod5. These avoid unwanted collisions by separating dyadic row blocks and matching CRT columns. The remaining three cell guards are placed at distinct mod15 columns 2,8,11 with rows 0/4,0/4,4 on the second sign.

```json
{"R":[{"p":"3","r":2,"b":1,"m":1,"plus":0,"minus":1},{"p":"5","r":4,"b":2,"m":1,"plus":1,"minus":3},{"p":"17","r":8,"b":3,"m":1,"plus":3,"minus":7},{"p":"11","r":10,"b":1,"m":5,"plus":5,"minus":0},{"p":"13","r":12,"b":2,"m":3,"plus":6,"minus":0},{"p":"41","r":20,"b":2,"m":5,"plus":16,"minus":6},{"p":"241","r":24,"b":3,"m":3,"plus":4,"minus":16},{"p":"331","r":30,"b":1,"m":15,"plus":29,"minus":14},{"p":"61681","r":40,"b":3,"m":5,"plus":22,"minus":2},{"p":"61","r":60,"b":2,"m":15,"plus":2,"minus":32},{"p":"1321","r":60,"b":2,"m":15,"plus":38,"minus":8},{"p":"4562284561","r":120,"b":3,"m":15,"plus":56,"minus":116}],"plus":109,"minus":102,"total":211,"holes":29,"uncoveredPlus":[7,23,31,39,47,63,71,79,87,103,111],"uncoveredMinus":[4,18,22,28,34,38,52,54,56,58,62,76,78,94,98,102,114,118]}
```

Independent exact replay:
```js
const A=[{"p":"3","r":2,"b":1,"m":1,"plus":0,"minus":1},{"p":"5","r":4,"b":2,"m":1,"plus":1,"minus":3},{"p":"17","r":8,"b":3,"m":1,"plus":3,"minus":7},{"p":"11","r":10,"b":1,"m":5,"plus":5,"minus":0},{"p":"13","r":12,"b":2,"m":3,"plus":6,"minus":0},{"p":"41","r":20,"b":2,"m":5,"plus":16,"minus":6},{"p":"241","r":24,"b":3,"m":3,"plus":4,"minus":16},{"p":"331","r":30,"b":1,"m":15,"plus":29,"minus":14},{"p":"61681","r":40,"b":3,"m":5,"plus":22,"minus":2},{"p":"61","r":60,"b":2,"m":15,"plus":2,"minus":32},{"p":"1321","r":60,"b":2,"m":15,"plus":38,"minus":8},{"p":"4562284561","r":120,"b":3,"m":15,"plus":56,"minus":116}];
let a=0,b=0;
for(let i=0;i<120;i++){if(A.some(p=>i%p.r===p.plus))a++;if(A.some(p=>i%p.r===p.minus))b++}
if(a!==109||b!==102||a+b!==211)throw Error("counts");
for(let p of A)if((p.plus+p.r/2)%p.r!==p.minus)throw Error("phase");
console.log(a,b);
```

Full prime bank (including the odd-order guards excluded here) was recovered by factoring 2^120−1; every listed prime is below 5×10^9, so primality and factorization can be independently verified by literal trial division and multiplication including repeated factors, and each multiplicative order by modular iteration.
```json
[{"p":"3","r":2,"b":1,"m":1},{"p":"7","r":3,"b":0,"m":3},{"p":"5","r":4,"b":2,"m":1},{"p":"31","r":5,"b":0,"m":5},{"p":"17","r":8,"b":3,"m":1},{"p":"11","r":10,"b":1,"m":5},{"p":"13","r":12,"b":2,"m":3},{"p":"151","r":15,"b":0,"m":15},{"p":"41","r":20,"b":2,"m":5},{"p":"241","r":24,"b":3,"m":3},{"p":"331","r":30,"b":1,"m":15},{"p":"61681","r":40,"b":3,"m":5},{"p":"61","r":60,"b":2,"m":15},{"p":"1321","r":60,"b":2,"m":15},{"p":"4562284561","r":120,"b":3,"m":15}]
```

The arithmetic structure is the same 3×5 torus grid underlying the [CM chart comparison](https://github.com/eliottcassidy2000/math/blob/85f09c5bda9e2010d59b8fbbf29117d44e46863f/research/shannon-eisenstein-torsion-riesel-three-chart-126-overlap.md). The missing three useful hits arise from a forced shared column, analogous to the [Mondrian puncture-meridian relation](https://github.com/eliottcassidy2000/math/blob/f899e9ad56b3a1a5c27723409340b3d38450745c/research/shannon-tournament-surface-classification-and-mondrian-seam-homology.md), where a local incidence count is not globally independent. This is an exact finite theorem rather than a proof that all periods lack self-dual covers.
