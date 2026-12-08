# The repunit's hidden divisor rows in a Ford chart

The [physical 27–6–6–2 table](https://github.com/eliottcassidy2000/math/blob/13372faf1dd78f8c7d82e5d415b2c7269a4bf2f3/05-knowledge/results/chess_39_aliquot_40_marked_41_binary_grid_20261208.md)
has signed readings \(41,25,25,17\). The ternary ladder below is
a continuation of the **count ledger**, not a proof that every
entry at every depth is a physical tournament contact count.

## 1. What the signed reading predicts and precisely omits

For odd depth \(m\ge3\), put \(R=(3^m-1)/2\). With the two equal
arms of length \((R-1)/2\), the four-cell ledger is
\((2R+1,(R-1)/2,(R-1)/2,2)\). Its Boolean signed readout is
\[
(3R+2,\ 2R-1,\ 2R-1,\ R+4).
\]
Since \(3\nmid R\), the proper-divisor sum is \(s(3R)=4\sigma(R)-3R\).
Consequently
\[
s(3R)-(R+4)=4\sum_{1<d<R,\ d\mid R}d .
\]
The signed reading keeps exactly the end divisor rows \(1,R\).
It agrees with the aliquot reading exactly when \(R\) is prime.
At depth three the end rows are all there is (\(R=13\), giving 17).
At depth five, \(R=121\), the signed readout is 125, the aliquot
sum \(s(363)\) is 169, and the difference 44 is four full copies
of the missing row of length eleven.

## 2. Ferrers rows push forward to weighted circles

Make a Ferrers diagram with row lengths the divisors \(d\mid R\).
Label cell \(k\) of row \(d\) by the fraction \(k/d\), with
\(0\le k<d\). Reduce it to \(a/q\) and draw the
[Ford circle](https://www.maths.ed.ac.uk/~v1ranick/papers/ford.pdf)
of radius \(1/(2q^2)\). The **unweighted** drawing is exactly the
circles of the single terminal row \(R\): every smaller row is a
subgrid of that row. Therefore drawing the circles alone loses
exactly the data this comparison is about.

At any reduced \(a/q\) with \(q\mid R\), the exact sheet count is
\(\tau(R/q)\): the preimages are \((d,k)=(qh,ah)\) for every
\(h\mid R/q\). The inverse is lossless if the cofactor \(h\)
is kept. The end rows alone give every circle one sheet, with an
extra sheet at 0. In particular
\[
\sigma(R)=\sum_{q\mid R}\varphi(q)\tau(R/q),\qquad
s(3R)-(R+4)
=4\sum_{q\mid R}\varphi(q)(\tau(R/q)-1-[q=1]).
\]
For \(121\) the hidden row stacks an extra sheet on the origin
and on the ten circles with reduced denominator 11. None of
these eleven circles needs to be added to the outline; every one
already occurs in the 121 row.

This is a direct way to combine the
[divisor versus Fibonacci-address strand distinction](../area840_zeckendorf_operation_strands_20261201/README.md)
with Farey reduction. Use Zeckendorf words for the two integer
coordinates if desired; e.g. \(11=8+3\) and \(121=89+21+8+3\).
One can index all \(k\) in each row by Fibonacci blocks and carry
exactly as before. But the word of the **reduced numerator** stays
the same for all sheets. At \(1/11\) the unreduced cells
\((d,k)=(11,1)\) and \((121,11)\) give different word addresses;
at 0 even the unreduced numerator is always zero, so the row or
cofactor has to be marked separately. Fibonacci normalization
is reversible as an integer code; Farey cancellation discards a
variable. They are not the same compression.

## 3. What a tangent edge can and cannot detect

Use all consecutive pairs \(k/R,(k+1)/R\), including both endpoint
pairs. Put \(g_k=\gcd(k,R)\). The reduced Farey determinant at that edge
is \(R/(g_k g_{k+1})\), since the unreduced determinant is R.
The two circles are tangent iff this is one. Also \(g_k,g_{k+1}\)
are coprime because the integers are consecutive. Hence a tangency
occurs iff the full prime-power factors of R assign to the two
ends with no factor split. Conversely a coprime ordered factorization
\(de=R\) gives exactly one tangent edge by CRT:
\(k\equiv0\bmod d,\; k\equiv-1\bmod e\).
This proves exactly \(2^{\omega(R)}\) tangent edges **among consecutive
cells of the uniform R-grid**, not among all pairs of circles.

Both \(13\) and \(121\) have only the two end tangencies. Tangencies
detect distinct prime packets, but they cannot detect repeated
powers in one packet. The divisor-row weights can. In particular
if \(R>1\) and this tangent count is two, \(R=p^e\). If it is
composite and its aliquot defect is \(\Delta\), then
\(\Delta/4=p+\cdots+p^{e-1}\). In particular \(\gcd(R,\Delta/4)=p\),
and \(e\) is determined by \(R\) and \(p\). At 121 the mark is visible even
though the tangent criterion alone is silent.

## 4. Prime depth is a clock, not a certificate of primality

At an odd prime depth p, every reduced denominator \(q>1\) in the
row has \(\mathrm{ord}_q(3)=p\): it divides p, and order one would
force \(q\mid 2\), impossible for odd q. In particular at depth
five, denominators 11 and 121 return together after exactly five
steps, but their Ford radii are different. A clock alone cannot
detect the intermediate row either.

At a prime depth p each prime factor of R is at least \(2p+1\):
its order is p and its prime-minus-one is even. If the repunit is
composite, the defect therefore satisfies \(\Delta\ge4(2p+1)\).
Equality requires an only intermediate divisor \(2p+1\), so
\(R=(2p+1)^2\). This is attained at p=5 and only there: p=3 gives
13; for \(p\ge7\), already at 7 the exponential \(3^p\) is
strictly larger than \(2(2p+1)^2+1\) and grows faster thereafter.
There is a second bound if R is not a prime square:
some complementary proper factors \(d,R/d\) are distinct, whence
\(\Delta\ge4(d+R/d)\ge8\sqrt R\).
Thus 44 is the sharp minimal defect relative to prime depth,
not an arbitrary accidental difference.

Replay: node replay.cjs. It verifies weighted Ford fibers, consecutive-grid
tangencies, the signed and aliquot examples, the clock at small prime
depths, and the two Fibonacci row codes.
