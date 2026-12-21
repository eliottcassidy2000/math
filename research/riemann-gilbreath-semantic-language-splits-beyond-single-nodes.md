# A semantic split the structural Gilbreath quotient misses

The [global dynamic factorization](https://github.com/eliottcassidy2000/math/blob/f4274594106a7bd766eb93ea14a3286310af884a/research/gilbreath-single-vertex-language-cut-exact-dynamic-factorization.md) splits exactly when it sees one cut vertex. Here is a stronger exact test and a positive fixed-sum, fixed-parity counterexample to completeness of the one-vertex trigger, even after alternating structural quotients to a fixed point.

## The exact cut test

For a prefix word u let P(u) be the set of cut vertices it can reach, and for a suffix v let Q(v) be the set of cut vertices from which it can be read. Restrict to nonempty masks in each direction; in a trimmed graph these are precisely the projections of the full language. A concatenation is accepted iff P(u) and Q(v) intersect. Hence the cut factors iff the two mask families are cross-intersecting. It is enough to test the inclusion-minimal distinct masks on each side. Unlike testing whether all internal states have the same prefix or suffix language, this can certify a genuinely multi-vertex rectangle.

Compute the left mask families by a labeled subset walk from the root, and the right families by the same walk on the reversed graph. Discard empty masks, deduplicate equal masks at each level, and remove supersets only after reaching the tested cut. The last qualification matters: a smaller intermediate mask can die under a label a larger mask still supports. A cap on determinization is safe when exceeding it means “unknown, keep the original factor,” never “split.” A disjoint pair of masks also gives a certificate of a missing concatenation by retaining one predecessor word per mask. When the test passes, the two factors are the projections of the original NFA, obtained by making every cut vertex terminal on the left and initial on the right. No determinized graph is required downstream.

This is a finite arithmetic tensor criterion: existential composition through the cut is Boolean matrix multiplication. Instead of enumerating all prefix/suffix words or computing the product explicitly, the test checks two antichains of subsets of the interface. It can still take exponential time in its width; there is no universal runtime improvement claim.

## Real absolute-difference example

For a in {1,3}, b in {1,3,5}, take the six positive tapes
`[1,1+a,5-a,1+b,10-b,6]`.
The two independent length-two blocks have fixed sums 6 and 11 and fixed coordinate parities; the external labels are fixed. Under three consecutive adjacent absolute-difference folds they give:

| a | b=1 | b=3 | b=5 |
|---|---|---|---|
| 1 | (1,5,1) | (1,1,1) | (1,1,1) |
| 3 | (1,5,3) | (1,1,1) | (1,1,3) |

The exact language after trimming the leading 1 is {1,5} × {1,3}. Yet applying the published fold transducer and alternating suffix and reversed-suffix quotients to stability after each fold yields three vertices at the inner cut, not one. In one indexing the incoming masks for 1 and 5 are {0,1} and {0,2}; the outgoing masks for 1 and 3 are {0,1} and {1,2}. All four intersections are nonempty, even though no single state carries the full rectangle. Every state's pair of labeled signatures remains structurally distinct after trimming the leading 1.

To replay, start with a chain whose first and last labels are fixed, whose middle blocks independently branch on the first height and then rejoin on the second. Use foldNFA and reduce with mode 2 from the [bidirectional implementation](https://github.com/eliottcassidy2000/math/blob/a915abe5e83aebbb50c4436a05e11d2369a21efd/research/gilbreath-two-anchor-wheel-3001-bidirectional-nfa-language.md). The third folded graph after leading trim has edges:
```
root: (1,0), (1,1), (5,0), (5,2)
0:    (1,sink)
1:    (1,sink), (3,sink)
2:    (3,sink)
```

This is an exact missed split for the algorithm, not a claim that these six tapes are an actual prime-wheel completion language. The next useful measurement is how many such cuts occur in the wide 2909 or 3001 factors with a small subset budget, and before rather than after peak width.
