# The hybrid startup guard frontier

Use the 45 startup prefixes of the eight-gap span theorem, requiring all eight bottoms to be binary. With exactly k whole-prime wheels, the minimum numbers of additional absolute composite exclusions for k=0,1,2,3 are **30, 6, 1, 0**. Any primes are allowed as wheels; each absolute exclusion blocks one named value at every rank.

The new one-wheel optimum is unique in its choice of wheel: modulus 3, together with the five fixed exclusions 25,35,49,65,77 and one of 115,119,121. Thus three banks attain the optimum. For two wheels the only optimum is {3,5} plus exclusion of 49. For three wheels and no exclusions, the three singleton squares force {3,5,7}. The same claims hold with the final endpoint pinned.

## Exact contraction and replay

Start from the 11 forced singleton guards and 224 residual minimal composite sets of [Cauchy's absolute-guard replay](./cauchy-gilbreath-eight-span-thirty-absolute-composite-guards.md). Use all 235 as hyperedges. They are the inclusion-minimal bad composite sets: discarding a superset remains valid when a wheel kills any edge containing a composite divisible by that prime. For a given wheel q, remove those edges; the rest are exactly the constraints on absolute exclusions. Both endpoint models have the same hypergraph by the source witness replay.

Use the source solver on each filtered family, changing only the argument. Prime divisors of hyperedge entries are the only wheels that can remove a constraint. The exhaustive one-wheel results are:
```
q       3  5  7 11 13 17 19 23 29 31 37 41 43 47 53 59 61 67 73 83
cost    6 16 19 25 23 27 27 27 27 30 29 28 30 29 30 30 29 29 30 29
```
For two wheels, covering all but at most one of the singleton constraints demands {3,5}: omitting 3 leaves several powers of 3 regardless of the other choices, and keeping 3 but omitting both 5 and 7 leaves at least the two distinct squares 25 and 49. The remaining competitor {3,7} must exclude 25, but the exact-span tape (37,41,43,55,59,61,65,67) starting at 31 passes those guards and fails at the fourth append (as in the hybrid classification). For {3,5}, excluding 49 suffices by the existing hybrid replay. With zero wheels the optimum 30 is the source result.

This compares the full-wheel compression and the named-value quotient on exactly the same unsafe tape sets. It does not infer adjacency or renewal of actual primes.
