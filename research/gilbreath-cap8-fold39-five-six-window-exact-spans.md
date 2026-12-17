# Exact five- and six-window spans at cap eight, fold 39

Extending the [four-window search](https://github.com/eliottcassidy2000/math/blob/a3910a518fa9b59f19fbc2a53020705832e8b810/research/gilbreath-cap8-fold39-four-window-trillion-span.md), the sharp spans in the joint modular relaxation are **2,832,962,422,290 for five starts** and **10,930,473,934,800 for six starts**. Each minimum has exactly two marked configurations, exchanged by reversing the physical pattern.

Letters are the six marked gap words of the [precursor](https://github.com/eliottcassidy2000/math/blob/55761ef6e07c1d0333c3d7059272901347870b44/research/gilbreath-cap8-fold39-billion-spacing-and-1e21-sieve.md). One representative of each pair is:

| Words | Displacements from the first start |
|---|---|
| B, C, C′, A′, A | 0; 1,039,237,038,840; 1,720,159,901,040; 2,025,515,331,420; 2,832,962,422,290 |
| B′, A′, C′, B′, C, B | 0; 749,462,884,170; 1,393,367,615,640; 3,582,425,306,460; 8,333,743,378,380; 10,930,473,934,800 |

Unlike the tight quadruple's inclusion of the tight triple, neither optimal five-window configuration contains a tight quadruple, and neither optimum six-window configuration contains a tight quintuple. Check this by subtracting all listed displacements and comparing to the previous optimal span. Thus extending just the previous winner would miss both minima.

## Exhaustive certificate

For each first mark, every later displacement has the form r_j−r_i+dM. It suffices to test all integer d from 0 through ceil(bound/M): a negative d cannot give positive displacement, and r_j−r_i lies strictly between −M and M. At primes dividing M the marked first class already avoids every forbidden residue. At every other prime p≤41k, retain the union of all translated site masks. Failure is permanent as more windows are added. No larger prime can be covered by 41k sites. Therefore, at k complete windows, the mask test is equivalent to admissibility by CRT; pruning any failed partial union is exact. All arithmetic on the displacements is integral and below 2^53. The following replay verifies both exclusion below the stated numbers and attainment at each.

```js
undefined
console.log(JSON.stringify(pack(5,2832962422290)));
console.log(JSON.stringify(pack(6,10930473934800)));
```

For actual windows these give necessary spacings when the starts exceed 199 and 241, respectively. No actual equality example is asserted. The recent [many-window asymptotic](https://github.com/eliottcassidy2000/math/blob/34062cc7047f738cea13bb1426d9d8b2cd10b309/research/ramanujan-gilbreath-cap8-fold39-many-window-sharp-asymptotic-order.md) is complementary: exact small-k spans do not specify its leading constant. The full-gap cap of eight and fold 39 remain essential to this calculation.
