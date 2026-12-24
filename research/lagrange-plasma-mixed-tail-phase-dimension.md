# Mixed post-split Collatz tails enlarge the dyadic phase bank

**Result.** The phase bank for arbitrary mixed tails has Hausdorff dimension between log_8(5) and log_8(6), strictly above the constant-tail dimension 1/3. The bounds are unconditional and concern finite closed prefixes with a stable precision convention, not a positive integer shift surviving forever.

## Exact model

Use the shortcut macros 101 and 110 with maps (9x+c)/8, c in {7,5}. Compare X=9^(-M), Y=9^(-M-h), with h=u2^(3g-2), u=3 or 5. Fix K>=1 and take g>=K+1. The first g macros coincide if they survive, and their first deposit is 7. Put t=8/9, A=9^h and B=lim_j (9^(2^j)-1)/2^(j+3), an odd 2-adic unit with B=5 mod 8. The squaring recurrence in the previous weight-two note proves stabilization, and binomial expansion gives A=1 mod 2·8^K and (A-1)/2^(3g+1)=uB mod 8^K.

Let C=9^(g-1) sum_(i<g) c_i t^i be the common prefix carry. At the split the actual relation is X_g=A Y_g+2d, where 2d=(1-A)C/8^g. Thus
```
d = -u B 9^(g-1) S  mod 8^K,   S = sum_(i<K) c_i t^i.
```
In the shrinking precision of the next K macros, 8d'=9d+z, where z=(c_X-c_Y)/2 takes values -1,0,1. For any such digit and any residue d satisfying 9d+z=0 mod 8, there is a compatible pair of macro letters; zero allows either common letter. Requiring both final endpoints odd is possible by lifting the Y endpoint once modulo 2, since the final actual intercept 2d_K is even. One may choose Y's macro word first and then lift its exponent: odd powers of 9 are not required here, as all powers of 9 fill 1+8Z at every dyadic precision and the first 101 residue is 1 mod 8. Later macro choices constrain successive residue digits, not the fixed first residue. This gives a nonnegative ordinary M representative at each finite test.

The K tail digits are therefore equivalent to
```
     9^g = Z/(u B S) mod 8^K,
     Z = sum_(i<K) z_i t^i,
     c_0=7,  c_i in {5,7},  z_i in {-1,0,1},
     z_0=+1 for u=3 and -1 for u=5.
```
All values on the right are 1 mod 8. Powers of 9 bijectively identify these residues with g mod 8^(K-1), and every class has representatives g>=K+1. This is an exact phase test for finite K under the stated precision convention. For u=5 the sign of the entire Z alphabet is reversed relative to u=3; multiplication by fixed 2-adic units therefore identifies the level counts. Neither identification treats 2-adic phases as ordinary integers held fixed through the limiting experiment.

## Strict dimension increase

At level i+1, fix one representative (S,Z) of a phase at level i. Its newborn digit takes the six offered values z_i-uBq c_i, up to a common affine bijection modulo 8, where q=Z/(uBS) is 1 mod 8. This follows by expanding the quotient to first order in t^i; t^i/8^i is an odd unit. The two c_i choices translate a three-term consecutive set by 2uBq, which is +2 or -2 modulo 8. Their union has exactly **five** distinct residues. Therefore any phase node admits at least five children; recursively choose five, keeping an explicit representative for each child. The uniform five-branch measure gives dimension at least log_8(5) by the cylinder mass bound. Conversely, the six named pair choices per level cover the whole bank by at most 6^(K-1) cylinders, giving dimension at most log_8(6). Old phase collisions need not stay collisions in later digits, so this argument does not imply exact dimension log_8(5).

Exact counts from direct quotient enumeration at K=1..8:
```
1, 5, 27, 147, 832, 4832, 28340, 167109.
```
For replay, enumerate S and Z modulo 8^K using t=8·9^(-1), c_0=7, z_0=1. Insert Z·S^(-1) in a set; the constant factor uB does not affect the count. The six choices per digit are independent in the named-pair census, not in its projected phase fibers. This distinction is also the point of [the weighted packing discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1798073197252859).

The [constant-tail phase bank](https://github.com/eliottcassidy2000/each-problem/commit/a90af171b81d5b49d1e2b8f9c4ac3904b6bd141c) is the restriction Z=±sum t^i and has dimension 1/3. Mixed tails thus enlarge the dimension qualitatively. An exact dimension would need to control how many distinct older representatives in one phase later separate. Neither bound yields a fixed integer phase of unlimited depth or a Collatz proof.

## Random source and archive cross-checks

- [Plasma, two-block words, lines 1–55](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/two_block_words.tex#L1-L55): the real nearest-integer wall has a separate all-time condition. The signed quotient here is dyadic and does not impose that real wall.
- [Literal tournament hexagon](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session168_computational_structures_20261103/cellular/NOTE.md): one deck bit distinguishes six labelled states from three class states. Our projection likewise loses named states, but has nonuniform fibers and is not a regular cover.
- [Monodromy relator quotient](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session170_holonomy_homotopy_20261103/monodromy/NOTE.md): an exact quotient must identify whole normal-closure orbits. Equality of finite phase prefixes here is weaker and does not remain an equality at the next level.
- [Holonomy probe question space](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session171_knots_information_20261103/fisher/NOTE.md): an observation preserves selected questions, not all physical states. Its linear rank formula does not apply to this nonlinear quotient.
- [Weighted 8×8 concept card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/64-tiling-sudoku-shadow-weighted-gluing.md): integral continuation weights survive as data that binary rank discards. Analogously, the full phase multiplicity bank may be more useful than support sizes alone.
