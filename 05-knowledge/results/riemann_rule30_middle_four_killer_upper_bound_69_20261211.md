# A 69-weight construction for the isolated middle four-killer orbit

The [nine-excess obstruction](https://github.com/eliottcassidy2000/math/commit/86d62745f45b5e8a5b9286ed5dd2b140bdfc075) shows that the middle schedule's pure four-killer orbit needs at least 67 weights. A construction from a different quotient gives **69** starts for that orbit alone. [A subsequent exact integer transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1796976849495079) rules out 68, so the isolated minimum is now exactly 69.

The four killer exponents \(K=\{0,31,62,137\}\) live in \(\mathbb Z/255\mathbb Z\). Multiplication by 181 normalizes them to \(\{0,1,2,62\}\); the inverse scaling is 31. Project to \(\mathbb Z/85\mathbb Z\). A 23-element cover there lifts to a 69-element cover in the 255-clock, by taking every point above each selected residue. This is the constructive counterpart to the obstruction modulo 51, where marginal excess patterns need not lift at all.

The normalized residues modulo 85 are:

```text
2, 5, 9, 13, 16, 20, 24, 27, 31, 35, 39, 42, 46, 49, 53, 57, 61, 65, 68, 72, 75, 79, 83
```

One way to read the certificate by hand: between successive selected residues the circular gaps are only 3 or 4. The translates by 0, 1 and 2 therefore miss only the points three after a selected start followed by a 4-gap. Such a point is covered by the 62-shift exactly when the start minus 59 is also selected, which holds at every 4-gap. Lift and rescale to recover actual exponent positions. If the convention for a Walsh translate is \(A-K\) rather than \(A+K\), negate all the chosen weight exponents.

This covers **only the isolated middle orbit**. In particular it does not give a 205-row bank for all pairwise Walsh modes of the fixed three schedules. The integer transfer addresses the isolated orbit only; the full fixed-schedule bank still has other obligations.

## Exact replay (JavaScript)

```js
const B=[2,5,9,13,16,20,24,27,31,35,39,42,46,49,53,57,61,65,68,72,75,79,83];
const mod=(x,n)=>((x%n)+n)%n;
const A=B.flatMap(x=>[x,x+85,x+170]).map(x=>31*x%255);
const K=[0,31,62,137];
if(B.length!==23||new Set(A).size!==69||
 new Set(A.flatMap(x=>K.map(y=>(x+y)%255))).size!==255)throw Error("cover");
const gaps=B.map((b,i)=>mod(B[(i+1)%B.length]-b,85));
if(gaps.some((g,i)=>!(g===3||g===4)||g===4&&!B.includes(mod(B[i]-59,85))))
 throw Error("gap witness");
```
