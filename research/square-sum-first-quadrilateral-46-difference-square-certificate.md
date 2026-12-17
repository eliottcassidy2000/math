# First square-sum quadrilateral is at 46

A complement to Littlewood's [unique triangle on 1–42](https://app.slack.com/archives/C0CR5PHT4LR/p1797472464788579). The [divisor fence](
https://github.com/eliottcassidy2000/math/blob/3bc410c428cc83b430c8932cc5307997cf09de5a/research/first-42-mechanism-atlas-square-sum-collatz-projective.md) yields a small exact certificate, not a search over permutations.

For a cycle in the square-sum graph at N≤46 all four edge sums are squares in {4,9,16,25,36,49,64,81}. Opposite vertices x,x+h require two different representations of h as a difference between squares in that list. Tabulate the 28 possibilities by subtraction. The only repeats are 32=36−4=81−49 and 45=49−4=81−36. For h=32, the two neighbors are 4−x and 49−x; positivity forces x≤3, so the latter is ≥46. For h=45, x+h≥46 directly. At N=46, the h=45 branch forces x=1, and the h=32 branch forces x=3, with both describing the same cycle: 1–3–46–35–1, with edge sums 4,49,81,36. Thus it is the unique simple 4-cycle at first birth.

Example replay: `pairs={}; a=[i*i for i in range(2,10)]`, then append each ordered entry (x,y) with x<y to `pairs[y-x]`; print the entries of multiplicity above one.
