# Hofstadter Q: pathwise barriers fail, but the weighted moment has a sharp diagonal gate

For [Erdős #422](https://raw.githubusercontent.com/google-deepmind/formal-conjectures/main/FormalConjectures/ErdosProblems/422.lean), combine the [exact diagonal precursor to a late 7](https://github.com/eliottcassidy2000/math/commit/dfd0a8b927a9e750af4f38bd61253ad0066c21a2) with the [leaf-weighted budget](https://github.com/eliottcassidy2000/math/commit/1867760a123874e51d9d4da5b2793293da118c6b). Keep the physical parent addresses a,b of each node v. Choose the next address with probability a/(a+b) or b/(a+b), rather than by subtree value. Put S(v)=(a+b)/v and define the path variable Z as the product of S(v) along the path, times 2/ell at the terminal leaf ell=1 or 2. Then
```
E Z = 2Q(n)/n.
```
This is literal path counting: each path has probability equal to its successive address fractions, hence its probability times Z telescopes to 2/n, independent of the terminal label. More generally put M_j(v)=E Z^j. The independent-address recurrence is
```
M_j(1)=2^j, M_j(2)=1,
M_j(v)=S(v)^(j−1) * [a M_j(a)+b M_j(b)]/v.
```
A first diagonal Q(v)=v therefore forces M_2(v)>=4 by Cauchy–Schwarz. Before such a diagonal every expanded path from v>=3 ends at leaf 2: the second parent can never be 1 on a legal prefix, and making the first parent 1 would require an earlier diagonal. Thus the frontier test only needs products of S, without the terminal factor.

A **pointwise** path-product bound of two cannot work. In the actual legal prefix, the path
```
6378,3235,1677,1015,499,265,130,66,35,15,7,4,3,2
```
has product 10360158813255394/5103439045481025 > 2, even though Q(6378)=3570. The multiplicative path correction has to be averaged, not certified on every branch. In contrast, in a replay through 2^22 the largest M_2 among n>=3 was 55/24 at n=4; the largest M_3 was also at n=4, about 3.5590. These are finite numerical checks, not global bounds. The signed integer path witness can be checked without floating point.

The practical joint test is therefore M_2<4, or a sufficiently tight internal superharmonic majorant for M_2. Closing it globally would rule out diagonal returns, and hence rule out a late 7 by the marked precursor theorem. Even that would not yet establish infinitely many omissions. This suggests a precise transfer of the two-switch and vitali-style budgeting mindset: a rare allowable branch can exceed its individual budget, so keep its natural address weight rather than discarding the whole chart.
