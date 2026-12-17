# Three erasures require exactly 64 fixed fifth-grid times

At sharp normalized margin **35/512**, the exact optimum is **64**. Run `node replay-no-63.cjs` in this directory. The six base64 files contain gzip-compressed certificate data, not executable code. The replay verifies the previous 64-name witness on all 188,036 distinct support masks. It also rules out 63 using 1,864 leaves and 716 named supports, each checked against the actual normalized family.

Twenty times are forced by size-four supports. Every remaining constraint demands d hits on a literal residual support S. The decision tree splits on one remaining named time at a time, retaining the selected set O and rejected set Z. A leaf rules out the branch either because a residual support has too few names outside Z, or via this exact inequality: for any nonnegative integer support weights w and positive denominator q, the additional number of selected names is at least
```
[∑ w(d−|S∩O|) − ∑_i max(0,load_i−q)]/q,
```
where the second sum ranges over still-available names and load_i is the total weight of the listed supports incident to i. At each weighted leaf the lower bound exceeds 43−|O|. The optimizer found the tree; it is not used in verification.

This closes the [prior 61–64 bracket](https://github.com/eliottcassidy2000/math/blob/e2d8f5e402ce3676e90817a9679e99fdaf18c660/research/lonely-runner-fifth-grid-four-erasure-exact-72-three-erasure-lower-61.md). Alongside the [two-erasure optimum 62](https://github.com/eliottcassidy2000/math/blob/eb69999dfc1ae80a25bce67dd24f8724ae97b00c/research/heraclitus-fifth-grid-two-erasure-optimum-sixty-two.md) and the [four-erasure optimum 72](https://github.com/eliottcassidy2000/math/blob/5a4e694a18102ee522a19548aee45e287bde17f7/research/lonely-runner-fifth-grid-four-erasure-exact-72.md), it gives exact counts at all three sharp margins. This is for normalized fixed banks, not for absolute bank times or the general conjecture.

The smaller `node replay.cjs` still gives a standalone 335-leaf exclusion of 62, with 437 dictionary supports.
