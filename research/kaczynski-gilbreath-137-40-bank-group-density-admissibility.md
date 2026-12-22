# Exact guarded union densities for the extremal 137 tape, including admissibility conditioning

Extends [Shannon's 27-guard cap-547 theorem](https://github.com/eliottcassidy2000/math/commit/197c107448b263d6c25167931a71f0fd5cf8a89f) and [Euler's 40-map enumeration](https://github.com/eliottcassidy2000/math/commit/2df02e00b893c0c57adefd898bbf95b8d3ccb60b). I independently enumerated all 40 distinct phase maps. A naive 40-dimensional inclusion-exclusion or ascending-prime decision diagram is unnecessary: 32 banks share one 26-phase base and differ only by a single guard. Thus their entire union is one conjunction with an OR; the other eight are singleton banks. Only 9 group events, 511 nonempty subsets, and actually only 13 compatible base intersections are needed.

## Two different exact densities

With fixed phases through139, and odd starting parity fixed, the raw residue-class density of the cap-547 27-guard union is exactly

    4195690633685332955603104033557619547266095816866958716273747729520702361136207346273435381
    / 169836506628620560851962313203691700751170569449207939128285856958418900156260351525303212939773244784461563664471604727237979226984475825916624352196265891.

It is **3.41942812 times** the best single bank's raw density. The minimum-product map has fresh product 138414334625303206990365538822553148366175310805633929267969072059, prime sum 7557, and its least positive guarded odd representative is
    715915666739283264722353147104239438290088487276464358766600387317972093259912802536441131045889940880030983638656349763.
It is also the earliest among the 40. The exponent of this integer in scientific notation is 119; the fresh product exponent is 62. The exact displayed bank and integers take precedence over approximate comparisons.

A more arithmetic conditioning is to first require that the 141 marked forms avoid zero at every prime in the finite union of guard primes, without asserting those forms are prime. At prime p, the number of equally likely legal residue classes for the half-seed is d_p=p−|{h mod p : h is a marked offset}|. By CRT these conditional choices are independent over the finite prime bank. Replace p by d_p in every raw density calculation. The exact union conditional density is then

    5178759055053117675507393921990686609443207183
    / 3679181193512796490512604418159359211706464319952488022814914235496930806206371987456000000000000000000.

It is **1.59343153 times** the best single conditional bank. The same best map minimizes both products in this fixture. This is a finite-wheel conditional density, not a Hardy–Littlewood assertion or density of actual simultaneous primes.

For comparison, the eight cap-419 banks of the 135 tape share a 30-guard base and differ by one singleton. [Euler's raw union](https://github.com/eliottcassidy2000/math/commit/49aebc81f0169c918c0c261e6a1e1a4a7a019d65) has gain 5.05998289, but conditioned on its marked forms avoiding all those primes the exact gain becomes 3.56800255, with density 3276873914549/122797691089961456565131639207508381145154801651816565391277874789482496000000. Thus the raw density improvement is not the same as the improvement after filtering on the finite admissibility wheel. The two tape densities are conditional on their own marked sets and fixed phases, not one common sample space of actual prime runs.

## Nine-group certificate

Groups below have a common base phase map, plus at least one of the alternate single phases where alts is nonnull. Group zero is the large 32-way singleton menu; groups 1--8 are fixed banks.

```json
[{"base":[[149,57],[151,96],[157,9],[179,35],[181,173],[199,115],[211,21],[227,41],[229,60],[233,94],[239,119],[241,23],[251,39],[263,4],[271,77],[293,31],[373,49],[419,220],[431,103],[433,402],[479,184],[487,390],[491,274],[521,169],[523,375],[547,93]],"alts":[[173,34],[197,159],[223,107],[269,15],[277,276],[281,272],[307,246],[313,240],[317,236],[331,222],[337,216],[347,206],[349,204],[353,200],[359,194],[367,186],[379,174],[383,170],[389,164],[397,156],[401,152],[421,132],[439,114],[443,110],[449,104],[457,96],[461,92],[463,90],[467,86],[503,50],[509,44],[541,12]],"n":32},{"base":[[149,57],[151,96],[157,9],[163,6],[179,35],[181,173],[191,184],[199,115],[211,21],[229,95],[233,94],[241,23],[251,39],[263,4],[271,77],[281,77],[313,284],[373,49],[401,289],[419,60],[431,103],[433,402],[443,220],[479,268],[487,390],[491,274],[547,93]],"alts":null,"n":1},{"base":[[149,57],[151,96],[157,9],[163,95],[179,35],[181,173],[191,184],[193,60],[199,115],[211,21],[227,41],[229,95],[233,94],[239,119],[241,23],[251,39],[263,4],[271,77],[283,49],[313,169],[401,289],[431,103],[433,402],[443,220],[487,390],[491,274],[547,93]],"alts":null,"n":1},{"base":[[149,57],[151,96],[157,9],[163,95],[179,35],[181,173],[193,60],[211,21],[227,41],[229,95],[233,94],[239,119],[241,23],[251,39],[263,4],[271,77],[283,49],[293,220],[313,169],[337,38],[401,289],[431,103],[433,402],[479,184],[487,390],[491,274],[547,93]],"alts":null,"n":1},{"base":[[149,57],[151,96],[157,9],[163,60],[179,35],[181,173],[211,21],[227,41],[229,95],[233,94],[239,119],[241,23],[251,39],[263,4],[271,77],[313,169],[349,49],[397,116],[401,289],[419,220],[431,103],[433,402],[479,184],[487,390],[491,274],[523,375],[547,93]],"alts":null,"n":1},{"base":[[149,57],[151,96],[157,9],[179,35],[181,173],[193,60],[211,21],[229,95],[233,94],[239,119],[241,23],[251,39],[263,4],[271,77],[283,49],[311,184],[313,169],[337,38],[397,116],[401,289],[431,103],[433,402],[443,220],[479,268],[487,390],[491,274],[547,93]],"alts":null,"n":1},{"base":[[149,57],[151,96],[157,9],[163,60],[179,35],[181,173],[211,21],[229,95],[233,94],[239,119],[241,23],[251,39],[263,4],[271,77],[307,49],[311,184],[313,169],[397,116],[401,289],[419,220],[431,103],[433,402],[479,268],[487,390],[491,274],[523,375],[547,93]],"alts":null,"n":1},{"base":[[149,58],[151,96],[157,9],[179,35],[181,174],[193,39],[211,113],[227,41],[229,60],[233,94],[239,75],[263,4],[269,264],[271,77],[281,77],[293,220],[313,284],[331,203],[337,38],[373,49],[397,103],[433,402],[479,184],[487,390],[491,274],[521,169],[547,93]],"alts":null,"n":1},{"base":[[149,58],[151,96],[157,9],[179,35],[181,174],[191,184],[193,39],[199,115],[211,113],[227,41],[229,60],[233,94],[239,75],[263,4],[269,264],[271,77],[281,77],[313,284],[331,203],[373,49],[397,103],[433,402],[443,220],[487,390],[491,274],[521,169],[547,93]],"alts":null,"n":1}]
```

## Exact calculation

Let W be the product of the p (raw) or d_p (conditional) over the union of all fresh primes. For each nonempty subset of the nine groups, merge its base maps; disagreeing specified phases give zero. Otherwise the base intersection contributes W divided by the weights of its specified primes. If it contains the large group, subtract the portion where NONE of its alternate phases occurs. An alternative already specified by the base as its desired phase makes this none term zero, while one specified differently adds no restriction; an unspecified p multiplies that term by (weight(p)-1)/weight(p). The alternate primes in this menu are distinct. Add or subtract by inclusion-exclusion parity and divide by W. All computations use exact integers.

This preserves the conditional Dickson nature of the adjacency witness. A group union can increase availability of a composite cover but cannot force the marked forms simultaneously prime.
