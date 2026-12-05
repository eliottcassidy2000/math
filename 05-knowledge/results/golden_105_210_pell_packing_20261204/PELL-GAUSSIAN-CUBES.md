# Fixed-hypotenuse Gaussian cubes carrying the Pell diagonal

The [marked Pell face](PELL-TOURNAMENT-FACE.md) encoded the two side moves and the diagonal. Its separate fixed-odd-leg cube did not preserve the concrete diagonal. Here a **single fixed-hypotenuse cube** does preserve that diagonal as a word in chord flips. [Exact integer replay](pell-gaussian-cubes.mjs).

Let \(n=d(d+1)/2\), with \(d\) the triangular rank along the Pell sequence, and write \(x=2d+1,\ y^2-2x^2=-1\). The Pell recurrence \((y,x)\mapsto(3y+4x,2y+3x)\) starts at \((1,1)\), and \(d\) is even. In the Gaussian integers,
\[
n+(n+1)i=gh,\qquad
g=(d+2)/2+(d/2)i,\quad h=d+i .
\]
Conjugating \(g\) makes \((n+d) -(n-d-1)i\); the absolute coordinate pair is the **actual** norm-preserving sum–product diagonal, not just a vector with the same number of embeddings.

## Exactly when the diagonal remains primitive

\[
N(g)=(d^2+2d+2)/2,\quad N(h)=d^2+1,\quad
\gcd(N(g),N(h))=\begin{cases}5&d\equiv2\bmod5,\\1&\text{otherwise.}\end{cases}
\]
Indeed any odd common divisor divides both \(d^2+1\) and \(2d+1\), and therefore divides 5 by \(4(d^2+1)-(2d-1)(2d+1)=5\). The gcd of the two new operands also is 5 precisely on that residue, and 1 otherwise: their difference is \(2d+1\) and \(8(n-d-1)\equiv-5\pmod{2d+1}\). The residues of \(d\) modulo 5 on the first six Pell steps, including the initial zero step, are \(0,2,4,4,2,0\), repeating since the pair \((y,x)\) returns modulo 20. Thus at **every third stage \(j\equiv1\bmod3\)** the diagonal leaves the primitive cube. Stage 1 gives the boundary pair \((0,5)\); stage 4 gives a positive pair but still fails primitivity. This is a restriction on the literal diagonal even when the hypotenuse supports other primitive triangles.

## Eight tilings on one common hypotenuse

For an odd hypotenuse \(C\), each split rational prime power must be assigned entirely to one of its two Gaussian prime orientations: using both would divide the two Euclidean parameters by the rational prime. Gaussian unique factorization (the norm is Euclidean by rounding both coordinates) gives the converse and shows that different orientations yield different primitive triangles modulo units and overall conjugation. Anchoring one prime then gives \(2^{r-1}\) triangles for \(r\) distinct primes, all split. Given the signed legs \(a+bi=z^2\), reduce \(i\) to either root of \(-1\) modulo any prime packet \(p\): exactly one root makes \(a+bi\) zero. This reads that conjugation bit directly. If only absolute legs are given, choose overall conjugation first with the marked packet. Overall sign does not affect the test.

The first stage with four distinct primes is stage 6, \(n=139954815,\ d=16730\). Factor
\[
g=(1-14i)(-552+637i),\quad h=(1-6i)(452+2713i).
\]
The four respective prime norms are \(197,710473,37,7564673\), and the common hypotenuse is \(39174700763278081\). Hold the last factor fixed and assign the other three conjugations to chords \(13,24,14\). Multiply the Gaussian factors, square, and take the absolute coordinates as legs. This yields **every** primitive triple on that hypotenuse. The operand pairs before squaring, with \(1,2,4\) marking those flips relative to the original pair, are:

| Mask | Operand pair |
|---:|---|
| 0 | 139954815, 139954816 |
| 1 | 118641900, 158426009 |
| 2 | 118622960, 158440191 |
| 3 | 139938084, 139971545 |
| 4 | 86998940, 177780441 |
| 5 | 60847416, 188340895 |
| 6 | 111403545, 163596916 |
| 7 | 87020191, 177770040 |

The two reflected-chord flips compose to the **literal** original diagonal, mask \(0\to3\), dropping the product by \(559819260=4n\). Translate the bit origin by \(10\) on the marked face to recover the earlier \(10\leftrightarrow01\) presentation; in the numeric masks reflection swaps the reflected coordinates and toggles both.

The single-conjugation intermediate pairs cannot be the arithmetic intermediate \(139931155,139978476\): the latter has squared norm larger by \(8n\). The earlier marked face preserves the two incidence types; the Gaussian cube preserves the two involutions and their composite. This obstruction rules out identifying all intermediates while insisting on one fixed hypotenuse.

## 64 settings, and a sharp cost for the diagonal

At stage 8, \(n=161507735340,\ d=568344\), the common hypotenuse is \(52169497149633985301881\) with prime factors \(97,509,569,5749\) from \(g\), and \(277,5189,224729\) from \(h\). This is the first stage with seven distinct primes (the counts at positive stages 1–8 are \(1,2,2,3,3,4,4,7\)). The Gaussian factors up to units are
\[
g:\;(4-9i),(5-22i),(13+20i),(50-57i),\qquad
h:\;(9-14i),(17+70i),(155+448i).
\]
Fix any packet for the anchor. Then six remaining switches give the entire 64-state cube of primitive triples; choosing three switches for the spine restricts to a fixed eight-tile face. The original diagonal sends the pair to \(161507166995,161508303684\).

An anchor in \(h\) makes the diagonal a four-single-packet word; an anchor in \(g\) makes it a three-packet word after overall conjugation. Thus **three is optimal at stage 8 if each arc is one prime-packet switch**, and no such labeling can make the diagonal a two-chord move. If composite switches are allowed, anchor in \(h\), take the four \(g\)-packet directions \(e_1,\ldots,e_4\), and replace basis direction \(e_2\) by \(e_2+e_3+e_4\), keeping all other directions. Assign this composite and \(e_1\) to the reflected chords. They commute and again make the diagonal a two-chord move, at the exact cost of one multi-prime generator.

The fixed-odd-leg cube, marked sum–product face, and fixed-hypotenuse cube transport different structures. The shared invariant here is the precise conjugation word that survives when one forgets the individual moves.
