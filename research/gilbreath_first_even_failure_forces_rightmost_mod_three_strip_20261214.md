# First even wall failure: the last height-three bridge must be rightmost

Combine [Lagrange's flat strips](https://github.com/eliottcassidy2000/math/commit/83b78b288ba5f492ceb19b14f71be3c4f42dc48f), [Shannon's mod-three separator](https://github.com/eliottcassidy2000/math/commit/a478293dbbd1c48ce5a2eded15a15adc7e6cdd8e), and [forced gcd toll times](https://github.com/eliottcassidy2000/math/commit/1fa790f1cf27346364f8b7eb8986648dcce4313d). Work with prime half-gaps anchored at 3.

## The first even failure is generated on the rightmost edge

Suppose d is the first wall depth with height h≥2 and h is even. Let s<d be the last wall depth of height 1, which exists since the depth-zero height is 1. The left edge of the cone starting at row s is (1,0,...,0,h). Its top row, a segment of the original row s, is exactly
```
(1,1,...,1,1+h).
```
Indeed the initial sequence of zero wall differences forces each newly involved row-s entry to equal 1, successively. At the final step the new entry differs from 1 by h: with all previous entries equal, the final wall value is their new difference, independent of any sign. Nonnegativity excludes 1−h. After row s the apex cone consists of a single rightmost spike of height h on each row, with all earlier entries zero. Thus the physical larger-parent route is forced to occupy the rightmost index in each row from s onward. At step s it skips exactly 1, then skips only zeros. This positional strengthening needs the *first* failure, not merely an even endpoint.

## Height five gives a strictly stronger mixed-modulus separator

If that first failure has top origin of height 5, the low-origin argument gives h=2, with tolls 1 at steps 0 and 1, then exactly 1 at s≥2. From row 2 through row s its chosen branch has constant height 3. Its row-s location is now known exactly: x=d−s, not merely x≤d−s. All row-two entries in the dependency interval of this marked cell must be multiples of 3 by zero-toll inversion. The condition is
```
every a_2(j) is divisible by 3 for d−s ≤ j ≤ d−2.
```
So a nonmultiple at the newest row-two cell d−2 alone rules out height five, even if the trailing white run was much longer than the previous overlap bound allowed. If s=2 the interval is the single newest cell. A nonmultiple at any of the last s−1 row-two sites suffices. This is separate from the older sufficient check on [d−s,s−2]: the guaranteed zone extends all the way to the right end.

More generally, for a first even failure from a raw source G and last earlier one at s, the same marked branch must have value h+1 at the rightmost cell in row s. If its earlier route can be proved constant there from some row r≤s, the entire terminal segment of row r from d−s through d−r must be divisible by h+1. This is an indexed target for the higher source tiers, not just a global parity constraint.

This does not exclude all prospective even failures: the terminal segment in the displayed condition still has to be ruled out on actual primes. The [unanchored family with the same charge profile](https://github.com/eliottcassidy2000/math/commit/2ceb35786477caa168cecb8f2f9c70238e7fd0c8) passes every local prime wheel at unbounded depths, so the position of the segment in the prime-3 cone is essential. For context, Maynard's [congruent consecutive runs](https://arxiv.org/abs/1405.2593) and the prime number theorem in progressions offer two complementary ways to cut a row-two segment of multiples of 3: the preceding row is constant mod 3 there; if that constant is nonzero, two neighboring gaps both divisible by 3 are impossible, while if it is zero all the raw gaps have the same residue, forcing that residue to be zero on a long strip of primes above 3. Quantitative transfer to the moving terminal band is a separate estimate.
