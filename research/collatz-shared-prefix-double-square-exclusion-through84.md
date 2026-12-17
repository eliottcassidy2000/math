# Through 84, the same-prefix double-square exclusion still holds but costs five primes

Extend the [83-prefix atlas](https://github.com/eliottcassidy2000/math/blob/14ac075bf909a893916934c66deb4dbec6a44ff1/research/collatz-shared-prefix-square-repairs-through-83-sharp-banks.md) using the [larger prime menu including the first shortening prime](https://github.com/eliottcassidy2000/math/blob/bfdb1054b4d7121f71c1ae81de43f4f80405aa5c/research/collatz-first-ternary-shortening-square-observable-and-veto-banks.md). All **9,538 marked orbit rows** through cap 84 are excluded by the small primes alone. The 6,132 new rows split as 2,282 and 3,130 on the two 5/13 cylinders, plus 180 each on the four 12/13 cylinders. The first shortening prime gives a genuine mark-induced local veto on 4,606 new rows, but none of those rows passes all smaller-prime local banks.

In the menu 7 through 97 and p₀=19,131,877, all four previously optimal four-prime banks fail; they leave respectively 36,24,16,17 new rows. Five primes are now necessary, and there are exactly five optimal banks under same-exponent gluing:

| Bank | Independent local checks suffice? |
|---|---|
| 7, 11, 19, 31, 71 | Yes |
| 7, 11, 31, 37, 47 | No |
| 11, 17, 19, 71, 19131877 | No |
| 11, 19, 71, 89, 19131877 | No |
| 11, 31, 79, 89, 19131877 | No |

For the three banks using p₀, project away that last report and retain new rows which pass both square conditions locally at each of the other four primes. This leaves respectively 42,12,22 new rows. Of those, 40,12,20 are vetoed at p₀ specifically by the ternary mark, rather than by an empty unshortened mask. The underlying certificate still concerns only the six named prefix families.

## Replay

Generate RAW as in the linked cap-83 larger-menu proof, changing the repair cap to 84 and keeping the same per-row origin. For small p use the marked stride. For p₀ read the unshortened orbit using Euler's criterion, then replace the report by `n:n/9, B:B.filter(b=>b%9===0).map(b=>b/9)`, tagging the rows where this makes B empty from nonempty. The generic `scan` routine there (with its shared-period reduction inside `possible`) scans the same masks here; use size 5 after verifying sizes 1–4 are empty. Require R.length=9538 and:

```js
if(String(good)!==String([[7,11,19,31,71],[7,11,31,37,47],[11,17,19,71,19131877],[11,19,71,89,19131877],[11,31,79,89,19131877]])||
 String(local)!==String([[7,11,19,31,71]]))throw Error("84 bank");
```

For the local miss vectors use the original four banks in their displayed order and restrict any pass count to RAW rows of cap exactly 84, testing `possible` on their original joint masks. For the shortening census, test whether the selected marked p₀ set was empty yet its unshortened set was nonempty. More inverses, other fixed prefixes, and the global Collatz problem remain open.