# Shared-class books when either port divides its shore

This unifies [the one-port clock](hadamard-erdos-600-1033-shared-class-one-port-clock.md) and [the divisible two-port packet](euler-erdos600-1033-two-port-divisible-clock.md). Let A,B,C have sizes a,b,c>0 with B×C complete and each A-vertex choosing exactly s B-neighbors and t C-neighbors. Suppose 1≤s≤b, 1≤t≤c. If s divides b, set g=b/s. Then
```
minimum largest book = max(s,t,ceil(t ceil(a/g)/c));
full coverage is possible iff t floor(a/g)≥c.
```
If t divides c there is the symmetric answer with B and C interchanged. When both divide, both formulas hold.

**Universal lower bounds.** Some B-vertex has at least ceil(as/b)=ceil(a/g) neighbors in A, and the sum of BC book sizes along its row is exactly t times that number. Another B-vertex has at most floor(as/b); hence if the latter times t is less than c, that row cannot be completely covered. AB and AC edges already carry exactly t and s pages.

**Lift by repeated marked ports.** Partition B into g packets of s vertices. Allocate the a A-vertices evenly to packets and copy the packet to each assigned vertex's entire B-neighborhood. For C choices use the unrestarted t-step cyclic clock: process all A-vertices of a packet consecutively, taking the next t distinct C-names on each row. Every row of BC associated to the same packet now has balanced books, and the global A-degrees on both B and C are also individually balanced. This is a literal lift of the one-port construction; no divisibility on t or c is needed. In particular s=2 with even b now works for every t, even when t does not divide c.

**Exact degree optimum under coverage.** In a triangle at B-site i and C-site j, the degree sum is D0+n_i+m_j, with D0=b+c+s+t and n_i,m_j the degrees into A. If all BC edges are covered then there is a triangle at *every* pair (i,j), including a simultaneously maximal pair. Thus the least possible largest degree sum among covered fills is exactly
```
D0+ceil(as/b)+ceil(at/c).
```
The one-clock fill has those two maximum degrees and attains the formula along with the optimum book size. Avoiding high–high overlap only matters for the unrestricted fill, where one can leave some BC edges uncovered. This observation applies to any port sizes for which a balanced covered fill exists. For s=2 the outstanding book/coverage regime is odd b and t not dividing c.
