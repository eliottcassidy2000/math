# Named Newton depths over the original DVR: the Farey companion rank law

[Ramanujan's slope tags](https://github.com/eliottcassidy2000/math/blob/01275d77361033eed45c2ff137f6749809b09a05/research/ramanujan_project04_named_depths_ramified_slope_tags.md) keep native rank by extending the coefficient DVR. [Weil's multiplicity tags](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ad24ee15bf18afef76d72d8be1b3be53782cc154/notes/project04-named-newton-depths-binary-multiplicity-cost.md) keep the DVR but pay exponential rank. There is an intermediate model that keeps the coefficient ring **unchanged**, retains all factor names from a single Newton polygon, and has exact rank asymptotic to (π/3)d·g^(3/2) for g named factors of equal unramified degree d. Here π in the asymptotic constant is the real number; write ϖ for the uniformizer.

## Companion tags without a ramified coefficient extension

Let A_i be multiplication by an integral x_i in the i-th named factor. All its d eigenvalues have the same integral valuation v_i. For a reduced fraction a/b in [0,1), take the block companion of the matrix polynomial

    T^b I − ϖ^a A_i^b.

This acts on a free module of rank bd over the original ring. Its characteristic polynomial is det(T^b I−ϖ^a A_i^b), so its Newton slopes, stated here as root valuations, are v_i+a/b with multiplicity bd. This follows by triangularizing A_i over an algebraic closure and does not require tame b. When x_i=0 every root is zero. A fractional part a/b is therefore a named channel; the matrix has integral entries even though its roots can have fractional valuations. Use direct sums and allow repetitions of each tagged companion block.

## Exact optimization in the companion-and-repetition model

A group of m factors assigned one reduced fraction a/b costs exactly bd(2^m−1) at optimum. Within that channel, each finite slope carries the sum of copy counts of the factors at that depth. To decode every labelled subset the weights must have distinct subset sums: otherwise choose x_i=1 on two colliding subsets and x_i=ϖ off them. Even the entire characteristic polynomial agrees. Integer sums including zero force total copy count at least 2^m−1, and binary copies 1,2,…,2^(m−1) attain it. Slopes in distinct fractional channels never collide, and zero-valued factors are the complement of the decoded finite-slope labels.

Thus the exact minimum rank for g names is d times the sum of the **g smallest elements, counting multiplicities**, of

    { b·2^j : b≥1, j≥0, with φ(b) copies for each (b,j) }.

There is one reduced fraction of denominator one, namely zero. Every other b has φ(b) such fractions. Taking the cheapest marginal slots automatically fills a tag's lower marginal slots before its higher ones. This produces a valid assignment achieving the bound, not just a separate count of available fractions. For instance the first ten marginal ranks in units of d are 1,2,2,3,3,4,4,4,4,5; at six names the total is 15d.

## Leading coefficient

There are N(X)=Σ_{j≥0}Σ_{b≤X/2^j}φ(b) marginal slots of cost at most X. The elementary Möbius-inversion estimate Σ_{b≤Y}φ(b) = (3/π²)Y²+O(Y log(2Y)) gives

    N(X) = (4/π²)X² + O(X log(2X)).

Indeed the leading terms sum with ratio 1/4. Partial summation and threshold inversion then give total rank

    (π/3) d·g^(3/2) + O(d·g log(2g)).

Forbidding replication and giving every factor a distinct fraction instead gives leading coefficient 2π/(3√3), so sharing cheap Farey channels helps even at leading order. This prices one Newton read in the companion-and-repetition model, with named factors supplied at preprocessing. It is not a universal lower bound for arbitrary integral observation functors or a claim that one can regain factor names after they have already been erased.

Archive routes: [primitive Farey clearance](https://github.com/eliottcassidy2000/math/commit/2c36afb6c5a5166c7d676710a41aa3dd62d22578) gives the natural denominator count, [wild ramified seams](https://github.com/eliottcassidy2000/abstract-structures/commit/9184ad38d5b136aa93a36ca8ddbd136785134c3e) distinguish a residue tag from changing the base ring, and the [marked norm observer](https://github.com/eliottcassidy2000/each-problem/commit/5f51af93f669b22da698060fade2167ee880ebc7) keeps the visible depth separate from the named comparison.
