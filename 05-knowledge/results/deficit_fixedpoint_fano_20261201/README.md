# Deficit, fixed points, and the perfect 28 between 59 and 87

## 1. The two sums and the precise meaning of their excess

The displayed weighted contributions \(4,9,15,7,18,13,21\) sum to
87, not 88. The seven labels \(1,3,5,7,9,13,21\) sum to 59.
Their multiplicities are \(4,3,3,1,2,1,1\), so the difference is
not a new sum of seven independent quantities. It is the weight of
the extra copies after saving one representative of each label:
\[
87-59 = 3\cdot1+2\cdot3+2\cdot5+1\cdot9=28.
\]
There are eight extra copies. The polynomial \(3z+2z^3+2z^5+z^9\)
evaluated at \(z=1\) counts these copies; its derivative at 1 gives 28.
This is the natural ledger for the collapse of duplicate labels.

This also isolates what the calculation does **not** prove. In the
[PPVW table](https://math.mit.edu/~poonen/papers/bounded-ranks.pdf#page=23),
the first four entries under discussion are historical lower bounds
on ranks attained in infinite families, not rank thresholds. With
only the actual heuristic threshold column, replace the four 1s by
four 2s. The weighted and support sums become \(91,60\); the excess
becomes **31**, not 28. This checks the quantifiers in
[the previous torsion ledger](../torsion_thresholds_square_sum_20261129/README.md).
The perfect number 28 belongs to the specified mixed label convention.
One should not identify its eight extra copies canonically with the
eight vertices in the next construction.

## 2. A precise arithmetic bridge from the mixed labels to the 20 fixed point

Write \(s(n)=\sigma(n)-n\), and define the signed surplus
\(D(n)=s(n)-n\). For fixed \(\lambda\) define \(T_\lambda(n)=s(n)-\lambda\);
the map may leave the positive integers elsewhere. A fixed point
satisfies \(D(n)=\lambda\). A two-cycle \((N,M)\) satisfies
\[
D(N)=\lambda+(M-N), \qquad D(M)=\lambda-(M-N).
\]
Deficit and abundance are therefore exactly paired around the shift,
not necessarily around zero. For an arbitrary finite cycle the
displacements telescope, giving average surplus \(\lambda\); that
condition alone need not imply a cycle. For \(\lambda=0\), the
[repo's Euler-factorization lane](../session177_odd_perfect_20261104/adjacent/AMICABLE_DEFICIENCY_BRIDGE.md)
applies to classical amicable pairs; a \(\lambda=2\) orbit below
is not usually called amicable without a qualifier.

At 28, \(s(28)=28\). At 20, \(s(20)=22\); thus the
[non-unit divisor sum in the 19–20–21 bridge](../bridge_19_20_21_20261201/README.md)
is 21, and \(T_2(20)=20\). The same \(T_2\) has exact connections
to **both** displayed totals:
\[
\begin{array}{lll}
2\cdot59=118 &\longmapsto 60,\\
2\cdot87=174 &\longmapsto 184 &\longmapsto 174 .
\end{array}
\]
The first identity is \(T_2(2r)=r+1\) for every odd prime \(r\);
here it lands on the corrected support sum 60. The second is not
just a numerological equality of values: \(174=6\cdot29\) and
\(184=8\cdot23\) have identical divisor sum 360, exactly
\(174+184+2\). Thus the signed surpluses are \(12,-8\), with mean
2. The replay checks by exact divisor pairs that it is the **first
positive nontrivial two-cycle of \(T_2\)**, ordered by its smaller member.

There is a short inverse behind the 174–184 example. In the chart
\(N=6p,\ M=8q\), for odd primes \(p>3,q\), equality of divisor sums
forces \(4p-5q=1\). Set \(p=5t+4,\ q=4t+3\). The shift is then
\(12-2t\). Requiring a positive shift leaves only \(0\le t\le5\);
the simultaneous prime test leaves exactly \(t=5\), hence
\((p,q,\lambda)=(29,23,2)\). The ordinary amicable equation
would require \(p=34\) in this chart. And the same 29 generates
the original totals through the affine pair \(2\cdot29+1=59\),
\(3\cdot29=87\), with displacement \(29-1=28\).

The fixed-point mechanism also explains the whole 20 tower. For
odd \(m>1\), multiplication of divisor sums gives
\[
D(2^a m)=2^{a+1}s(m)-\sigma(m),\qquad
D(2^{a+1}m)=2D(2^a m)+\sigma(m).
\]
Every fixed odd kernel thus passes a given deficit/abundance level
at most once. The exact level \(\lambda\) occurs if and only if
\((\sigma(m)+\lambda)/s(m)\) is an integer power of \(2\) of size
at least 2. For \(m=5\) the signed states at \(10,20,40\) are
\(-2,2,10\). For odd prime \(p\) the other readout is
\(s(2^a p)-1=(p+2)(2^a-1)\). In particular \(p=5\) begins
\(7,21,49,105,\ldots\), extending the arithmetic readout of the
[20/640 Moore leave](../moore_pentagon_leave_20_640_20261130/README.md).
The first two positive entries are the Chan–Pak gaps; the divisor
identity does not tell us which later entries are tournament counts.

## 3. The perfect surplus \(28=7+21\) has a literal Fano decomposition

Label the vertices of \(K_{2^r}\) by \(\mathbb F_2^r\). The unordered
edge \(\{x,y\}\) has color \(x+y\ne0\). Every color class is a perfect
matching, with one edge incident to 0. Set \(u=2^r-1\).
Deleting 0 splits the edge budget into
\[
\binom{2^r}{2}=u+\binom u2,\qquad
\binom u2=u(2^{r-1}-1).
\]
The matching ratio (remaining edges per deleted edge) is 3 exactly
at \(r=3\). Also the signed divisor surplus of this full edge budget
is \(u[\sigma(u)-(u+1)]\), by multiplicativity. For \(r\ge2\) the
budget is perfect exactly when \(u\) is prime, and abundant when \(u\)
is composite. In particular \(K_8\) gives the perfect 28, with 7
deleted edges and 21 remaining ones.

On the seven nonzero vertices the map
\[
\{x,y\}\longmapsto
\bigl(x+y,\ \{x,y,x+y\}\bigr)
\]
is a bijection from the 21 residual edges to Fano point-line flags:
invert it by removing the designated point from the line. This
explains two compatible sevens in the incidence ledger. The seven
color classes each contain three edges, and the seven Fano lines
each account for a triangle of three edges. The 21 pairs of
Hoffman–Singleton root branches can be indexed by these flags;
the labeling imposes no Fano symmetry on the physical contacts.

**A repair bound if that symmetry is imposed.** Label the seven
branches by the nonzero binary vectors, and give their second-layer
slots a common coordinate set. Suppose each branch matching depends
only on its color \(x+y\) and uses one of a set of pairwise commuting
involutions (identity allowed). The orientation of a matching does
not matter because it is involutory. For each pair \(a,b\) of distinct
colors, the unique other coset of \(\langle a,b\rangle\), not
containing 0, is a square alternating \(a,b,a,b\). Its transport
is identity, so it lifts to a forbidden square for every slot.

There are 21 such projected squares, three on each of the seven
four-sets complementary to a Fano line. To touch all three squares
on one four-set requires at least two changed branch pairs: one
edge is absent from one of its three squares. Every branch pair
occurs in exactly two such four-sets: the two endpoints admit
exactly two linear forms taking value 1 at both. Double counting
therefore forces at least **seven changed branch-pair matchings**
before this template can be Moore. The bound is sharp for
*hitting these projected squares*: in binary labels \(1,\dots,7\),
change edges of the heptagon with cyclic order
\(1,3,5,4,7,2,6\). The replay checks all 21 are hit. This is
not a sufficiency result for repairs, and it does not constrain
arbitrary Moore graphs without the matching hypothesis. It is the
square analogue of the [failed uniform transport at 20](../bridge_19_20_21_20261201/README.md).

The three applications share a lesson about what to preserve.
A fixed point needs the signed displacement, a torsion projection
needs multiplicities as well as labels, and a Moore matching needs
circuit information as well as pair counts. The arithmetic
\(7+21=28\) explains the Fano bookkeeping, not why the two
Hamiltonian counts are forbidden.

Run [replay.js](replay.js) with Node to check the exact numerical,
aliquot and Fano certificates.
