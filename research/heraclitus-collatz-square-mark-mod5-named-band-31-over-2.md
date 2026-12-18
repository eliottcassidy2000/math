# Modulo five and a named 21–23 move band give 31/2 per Collatz square mark

For a positive primitive ordinary +1 Collatz cycle, let k be its count of odd steps, h the count of halvings, and m the number of square-sum odd-to-odd edges being tracked. Then

    2(k+h) ≥ 31m.

This improves [Euler's fifteen-move potential](https://github.com/eliottcassidy2000/math/blob/2d941a12d8b6053c09564b89e70d3bedc27f3f2a/research/collatz-marked-square-exit-min-plus-budget-15.md). It is a conditional statement about the shape of a cycle, not an existence, nonexistence, or period theorem.

## Which memory mattered

Euler's finite model has a cost-15 self-loop on the 4-to-4 word G=(4,1,1,1,1,1). The root-square coordinate obeys 512 z'=729 z+4284. A fixed point modulo five would require z=3, not a square; in fact the surviving arrows are 1→4→0, and 0 cannot continue. Thus the extra modulus kills this entire inexpensive equality clock. However adding mod five alone to the old 21-move reset model is not the certificate below. Keep exact gap words through cost 23 before permitting an arbitrary reset, and retain the actual odd-site residue through those words.

Use Euler's graph construction with K=24, moduli 5, 11, 23 and named initial exponents 2,4,…,16 (the wildcard represents ≥18). For a gap of g odd steps and halving sum A, n=g+A; g≥4 implies n≥a+7 for its first exponent a. Thus a wildcard cannot start any gap of cost n<24. Known exponents are tested with the original dyadic and ternary co-root gates; on the additional factor five, the simple mark test is the same as on 11 and 23: ((2^a+3)x+1)/2^a must be square. Both source and target residues are joined by the actual mod-1265 affine word. For an unknown target exponent, allow a destination wildcard whenever any representative passes the original residue gates, without requiring the final odd-site square test there. This only enlarges the graph. For terminal exponents ≥18, the dyadic power is zero, while 2^c modulo 81 has period dividing 54. The even exponents 18,20,…,70 therefore cover every unknown terminal case. The replay checks through 74 for convenience.

Replace each cost-12 gap and its successor by a two-mark redirection of cost at least 39, as in the [deferred-cost lemma](https://github.com/eliottcassidy2000/math/blob/e3718cf13bde89929935459f5b9ea8567b3472c3). Every remaining cost ≥24 is allowed to reset from any state to any state. The potential d on the finite graph satisfies d(j)−d(i)≤2n−31 on every cheap arrow. For an expensive reset the allowance is at least 2·24−31=17; for a redirection it is at least 2·39−2·31=16. A range of 16 or less handles both. Sum the verified potential inequalities around the trace; all terms telescope.

## Exact replay

In Euler's linked JavaScript keep the definitions through the end of `check`, removing its final example invocation. In the declaration of `hi` in `graph`, change `{length:32}` to `{length:37}`, checking even target exponents through 74. Then append:

```js
const {N,E,K}=graph(24,[5,11,23]);
const H={N,E,K};
const d=check(H,31,2);
if (!d) throw Error("no potential");
let lo=0, hi=0;
for (const v of d) { lo=Math.min(lo,v); hi=Math.max(hi,v); }
for (const [i,j,n] of E) {
  if (d[j]-d[i]>2*n-31) throw Error("bad cheap arrow");
}
if (hi-lo>Math.min(2*K-31,2*39-2*31)) throw Error("bad reset");
console.log(N,E.length,lo,hi);
```

The verified receipt is **10,121 states, 170,415 cheap arrows with multiplicity, and potential range [−16,0]**.

The advance is not that 5 resembles a pentagonal cutoff. It is that residue-phase memory and a named cost band both change which transitions can be priced in the same potential; pooling the new band into a reset discards the evidence.
