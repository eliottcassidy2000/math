# From 5, 5, 7, 29 to an ordered pair on one Collatz step

Write \(k=2^n,\ P=F_n=2^k+1\). The
[height pairing](fermat-height-pairing.md) uses the Nim pile height
and a carry displacement as independent variables. For unit labels,
its minor through 3 is
\[
 \Delta(s,t)=B(3,3)B(s,t)+B(s,3)B(3,t).
\]
**OPEN.** Force \(\Delta(s,t)\ne0\) for some such pair at
**every** \(n\ge33\). A hit supplies the second null vector in the
[one-round rank test](fermat-first-round-rank.md). Under a prime
hypothesis the entire anchored table is zero. The results below
constrain where a hit would have to appear at a composite.

## Predictions and the decisive cases

These predictions were made at local head `79034538a9` before
pulling main. The anchor was the height minor, the side question was
whether two labels could be forced onto one edge, and the third
direction was to retain just one carry displacement with its additive
order. \(F_4\) is the prime control.

* **PROVED at squarefree moduli.** The predicted character behind
  \(5,5,7,29\) is \((s/D_+)\), with \(D_+\) the product of the
  prime factors where 3 is a square. Its nonsquare bit is
  \(D(s,s)\) for \(D=\Delta/Y^8\). The least positive unit hit,
  if any, is prime by complete multiplicativity. A zero diagonal
  everywhere can coexist with a nonzero alternating form.
* **FINITE-EXACT.** I predicted a diagonal obstruction or earlier
  mixed hit at \(F_9\) or \(F_{10}\), and guessed the pair
  \((5,7)\). [The first labels](fermat-height-labels.md) at
  \(F_5,\ldots,F_{11}\) are \(5,5,7,29,\text{none},7,5\) on
  the diagonal. The guess for the pair failed. At \(F_9\),
  \(\lambda=\eta(3)=111\) in local nonsquare bits, and the first
  mixed hit is \((13,17)\). Its projected vectors \(101,110\)
  intersect in exactly one bit. Each self-intersection is even.
  Three distinct nonzero classes give the three parts of the
  resulting graph. The zero class is isolated.
* **PROVED.** The prediction of about \(1/4\) and \(3/8\) hits
  for two and three distinct large prime factors, respectively,
  follows at squarefree moduli from the
  [exact edge count](fermat-collatz-minor-paths.md#adjacent-hits-and-their-exact-count).
  Multiplying by 2 and 3 leaves both projected labels unchanged.
  The addition in \(3z+1\) lets one step leave the old class.
* **PROVED.** [One half-count with additive orders retained](fermat-short-order-carry.md)
  detects precisely the nonzero rows, even with repeated factors.
  The spatial support has fewer than \(\sqrt P\) elements.
  This does not bound the work of finding that support.
* **PROVED under the indicated factor assumptions.** The small
  fraction prediction improves to a [full tensor span](fermat-integer-neighbors.md#the-ordered-tensor-statement)
  at exponent \(0.1317\). The proposed single fixed orbit as a
  uniform witness remains open.

## What the Collatz and Nim reductions buy

**FINITE-EXACT.** On the seven complete factorizations, the least
odd start giving an immediate simultaneous hit is \(631\to947\).
The least odd seed whose trajectory to 1 supplies the full rank at
all seven is 27. Its consecutive block
\[
                   47,\ 71,\ 107,\ 161
\]
alone gives ranks \(1,1,1,1,2,3,4\) of the full pair tables.
Adding one to each point gives a geometric progression of ratio
\(3/2\) consisting entirely of products of 2 and 3. Every translated
point then has zero projection. At \(F_5,F_8\) the only nonzero
point of the original block is at 107 in projected coordinates.
Thus demanding a hit at one of these three consecutive edges would
lose the rank. See the [trajectory proof and checker](fermat-collatz-minor-paths.md)
and the [partial-factor extension](fermat-partial-height.md) for
the different experiment with 19 further indices.

**PROVED.** For \(n\ge33\) at a composite with \(r=\omega(P)\),
a constructed trajectory supplies the whole rank \(r-1\) in at
most \(2(r-1)\) consecutive odd points. When every diagonal fails,
\(r-1\) points suffice with only the branch \(z\mapsto(3z+1)/2\).
These constructions depend on the factor coordinates.

For the small-label result, set \(X=P^{0.1317}\). A repeated
prime or a divisor in \((1,X]\) gives a
[direct null vector](fermat-height-pairing.md#a-deterministic-small-label-alternative).
In the remaining squarefree case put \(W=\lambda^\perp\),
\(V(s)=\eta(s)+(\lambda\cdot\eta(s))\lambda\). Then
\(D(s,t)=V(s)\cdot V(t)\). For **every** nonzero bilinear form
\(A\) on \(W\), one can make \(A(V(x),V(x+1))=1\) in either of
two ways.

* A positive fraction \(x=a/b\) with \(a,b\le X\) works in
  the given order.
* An ordinary positive consecutive pair \(j,j+1<X^2\) works
  allowing either order. For the symmetric form \(D\), halving
  the even input gives \(D(u,2u\pm1)=1\) with \(0<u<X^2/2\).

The [classification](fermat-integer-neighbors.md) isolates the
local quadratic terms that survive adjacent tests and the extra
diagonals invisible to coprime pairs. Rank at most six forces
those local terms to involve very few large primes. The
[prime tail](fermat-prime-tail.md) forces the opposite for every
nonzero projected row. The result bounds the labels before lifting
to a positive odd Collatz start. It leaves the dimension of \(W\)
undetermined.

## The new carry distribution and the missing bit

**PROVED.** The three individual bits from the
[three-block distribution](fermat-carry-high-moments.md) are
invisible to **every** height row for \(n\ge4\), at primes and
composites alike. Put \(L=2^k/(4k),\ t=L/2,\ y=3^t\) and
\(s=3^{L/4}\). Then \(y=s^2\), and \(s\) itself is a square,
since \(L/4\) is even. For every unit \(w\) and integer \(i\)
the orbit sum is
\[
 \pi\!\left((C_w+C_1)(r)
       \left[h(y^{i+1}r)+h(y^ir)\right]\right)=B(w,s)=0 .
\]
Indeed multiplication by \(y^i\) permutes doubling orbits and
preserves both pile counts by scaling the square starts.
The [height formula](fermat-height-pairing.md#the-measured-entries)
then kills the entire column since \(\eta(s)=0\).
This covers every XOR of these reads. The raw joint frequencies
under the short-orbit hypothesis can be nearly uniform at the
same time. Products of bits are outside the linear conclusion.

A different branch test uses \(J=1+2^{k/2}\). If \(J\) is
nonsquare at squarefree \(P\), its [projected column](fermat-height-labels.md#two-different-restrictions-of-the-anchored-form)
is nonzero. When \(J\) is a square, the
[predecessor run gap](fermat-predecessor-run-gap.md) constrains
every \(y^2\in J\langle2\rangle\). This alone leaves the prime
case alive. Even the composite \(F_8\) kills the entire \(J\)
column while admitting the diagonal 29.

**Boundary of the sign argument.** Suppose one retains only
multiplicativity, the global Jacobi bits \(j(u)\) on unit labels,
and the constraints for \(-1,2,3\). The formal three-coordinate
assignment \(\eta(u)=j(u)(1,1,1)\) respects every such rule and
projects to zero on every label. It has the same global signs as
a single coordinate. It fails to span the ambient space and cannot
be the true sign map on all units of a squarefree three-factor
modulus, by CRT. This is exactly the extra information used by
the tail argument. To close the problem one still needs a
nonunit witness or a nonzero projected carry read **without**
first positing a second prime coordinate.
