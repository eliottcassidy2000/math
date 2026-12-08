# The mod-9 vortex, the signed triple, and the nine-word carry

This revisits the old [Solfeggio digit atlas](../preprint_connections_solfeggio_digits_20261017.md)
and the [signed base-11 golden trace](../base11_fifth_golden_projective_105_20261208/README.md).
The results are about modular arithmetic on decimal words, not about
therapeutic or other physical properties of the frequencies.

## The signed word and the two collapsed words

Write the user’s signed triple in its given order:
\[
(-1,5,-7)\equiv(8,5,2)\pmod9.
\]
Thus its residue word is literally **852**, one member of the nine
[Solfeggio numerical labels](https://s3-eu-west-1.amazonaws.com/pfigshare-u-files/22896329/The_Book_of_528_eEdition.pdf).
The signed residues are a full ordered cycle of step \(-3\):
\(8\to5\to2\to8\). Multiplication by 4 acts in just that way on
the negative unit sheet. After negation the word becomes \(1,4,7\).
The positive principal units \(1+3a\) have \(a\in\mathbb F_3\):
their multiplication adds a, and multiplication by 4 advances
a by one. This is the order-three half of the
[vortex doubling orbit](https://vortexcommons.com/),
\(1,2,4,8,7,5\); doubling exchanges the two signs, while
its square preserves either sign. Cubing retains the sign but
loses a entirely, since \((1+3a)^3\equiv1\bmod9\).

The repeated triples are not rotations or invertible affine images
of the signed triple: every invertible map preserves distinctness.
They are the two opposite readings of a **quadratic fold** on the
same three addresses:
\[
Q(1+3a)=1+6a^2\bmod9,\qquad Q'(x)=8-Q(x)\bmod9 .
\]
At \(a=(0,1,2)\), \(Q\) gives \((1,7,7)\) and \(Q'\) gives
\((7,1,1)\). The fold identifies \(a=1\) with \(a=-1=2\)
while keeping \(a=0\) distinct. The reflection \(x\mapsto8-x\)
then exchanges the two output labels, fixing the unused positive
unit 4. This is an explicit relationship, not a claim about the
historical origin of those repeated triples. The protected
datum is the **position of the single exceptional reading**.
Under doubling, signs and the ternary addresses move; once
the fold is made, one cannot recover the full position of
both former arms.

## Nine frequencies as one clock with carry

Represent the digit 9 as zero in the residue calculation but as
9 when writing a frequency. The nine labels use the oriented words
\[
(a,a-3,a+3)\bmod9,\qquad a\in\mathbb Z/9.
\]
Apply \(D\): add one to **every digit** cyclically in 1..9.
This visits the nine actual labels in one ring:
\[
174\to285\to396\to417\to528\to639\to741\to852\to963\to174.
\]
It is not ordinary addition by 111 at every step; some digits wrap.
\(D^3\) is exactly right rotation of the digits, such as
\(174\to417\to741\to174\). The usual decimal digital root
reads \(3a\bmod9\), giving the three visible values 3,6,9
(9 labels residue zero), each with three positions. The digital
root and rotation count look like two ternary coordinates, but
\(D\) has order nine: every third step carries into the digit
orientation position. They are not independent order-three moves.

If both orientations are kept, there are eighteen words
\((a,a\pm3,a\mp3)\). Digitwise doubling \(U\) swaps orientation
and satisfies \(UDU^{-1}=D^2\). It does **not** preserve the named
nine-label list; for example it sends 174 to 258, the opposite
orientation over the 285 digit set. On the expanded eighteen words
it has two 6-cycles on the unit digits and three 2-cycles on
the nonunit digits. This is a concrete affine action, not an
extra spatial or acoustic force.

## How special is decimal?

In base \(B=3m+1\), put digits \(1,\ldots,3m\) on a cyclic ring
(use the top digit for residue zero) and form the \(3m\) oriented
words \((a,a-m,a+m)\). Their numerical values modulo \(B-1\)
are \(3a\), just as in decimal. Uniform digitwise addition has
order \(3m\), and doing it \(m\) times right-rotates the digits.
Each reduced digit-sum class has exactly three rotated words.
The exact sequence of clocks
\[
0\to C_3\to C_{3m}\to C_m\to0
\]
splits iff \(3\nmid m\): in a cyclic group the order-m and
order-three subgroups are complementary exactly when coprime.
Thus **base 10 is the first base in this construction where the
visible class and the hidden rotation have unavoidable ternary
carry** (bases 4 and 7 precede it). The projection
“keep the digit sum” is valid, but does not keep the carry that
moves the original word. This is another small exact example of
why a scale/phase mark can matter more than a coarse invariant.

Replay: node replay.cjs.
