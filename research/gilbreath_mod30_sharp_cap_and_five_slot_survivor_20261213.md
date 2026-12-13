# Gilbreath: a sharp mod-30 cutoff, and a five-slot survivor

2026-12-13. Local deterministic theorem and a periodic **wheel model**
counterexample, not a proof for the entire prime sequence. Work after prime 5,
or more generally with increasing integers whose residues are units mod 30.

Let g_i=(p_(i+1)-p_i)/2-1 and Dg_i=|g_(i+1)-g_i|. If five successive normalized
gaps are in {0,1,2,3}, then the apex D^4 g is 0 or 1. Hence any finite cap-three
block enters the binary rule everywhere after four cuts and stays there
as long as its internal cone is defined. The resulting fourth row is exactly
g_i XOR g_(i+4), with both operands reduced mod 2. The bound four is sharp
for actual consecutive primes: 11,17,23,29,31 have normalized row 2220,
whose first three cuts are 002,02,2.

## Proof and curried transfer

Start a word at residue u in (1,7,11,13,17,19,23,29). An edge labeled x in
0..3 advances u to u+2(x+1) mod 30; discard a nonunit. A right frontier keeps
the previous rightmost entry at each cut. Appending x replaces the frontier
by x, |x-b0|, ||x-b0|-b1|, and so on, where b are the old entries. This is a
finite-state transducer for a prescribed depth. One can also store a segment
as its *function* on incoming residue and frontier: concatenation is
composition, with a rejected segment sent to a sink. This is the exact seam
operation, not independent statistics of the halves.

The only hot legal four-letter words, with initial residue, are
(11,2220), (17,2202), (23,2022), (29,0222); each has apex 2. This table
and the fifth-letter count have the following self-contained replay:

~~~python
U = (1,7,11,13,17,19,23,29)
def words(u, n, w=(), b=()):
    if n == 0:
        yield w, b[-1]
        return
    for x in range(4):
        v = (u+2*(x+1)) % 30
        if v not in U:
            continue
        c = [x]
        for old in b:
            c.append(abs(c[-1]-old))
        yield from words(v,n-1,w+(x,),tuple(c))

assert [(u,w,a) for u in U for w,a in words(u,4) if a>=2] == [
    (11,(2,2,2,0),2),(17,(2,2,0,2),2),
    (23,(2,0,2,2),2),(29,(0,2,2,2),2)]
assert [sum(a==k for u in U for _,a in words(u,5))
        for k in range(4)] == [73,66,0,0]
~~~

A hand compression of the last check: conditional on a hot length-four
word, its neighbor's apex on either legal one-letter extension is always
1 or 2, never 0. For 2220 the left choices' values are {1}, right {2};
for 2202 and 2022 both sides give {1,2}; for 0222 they are {2} and {1}.
If neither four-letter subwindow is hot, the last difference is binary
anyway. Modulo 2, D=1+S (one-sided staggered Rule 90). Thus
D^4=1+S^4 mod 2, which now gives the exact integer value, not just parity.
In any subsequent clean cone D^(4+t) is the XOR over Lucas submasks j
of t of g_(i+j) XOR g_(i+j+4).

## The very next cap permits eternal nonbinary rows in this model

Repeat the normalized word (2,1,0,4,3) from residue 1.
The raw gaps are (6,4,2,10,8) and the residue cycle is 1,7,11,13,23,1.
The first two *cyclic* differences are (1,1,4,1,1) and (0,3,3,0,0).
From then on the row is 3 times a binary word, evolving by 1+S on five
periodic positions. Let J be the sum of the five cyclic shifts. Over F2,
(1+S)^15=I+J (all 16 binomial coefficients are odd; count each exponent
modulo 5). On even-weight words J=0, so this map is invertible and the
nonzero seed persists. It has period exactly 15: advancing by 1,3,5
from 01100 gives, respectively, 10100, 00110, 11110.
The cap-three cutoff therefore cannot be extended to cap four using
mod 30 alone, even if one allows arbitrarily many cuts.

For any finite enlargement of the 2,3,5 wheel, let L be the product of
its extra distinct primes. Multiply all raw gaps by L, and take the
starting coordinate congruent to L mod 30 and 1 at each extra prime.
The states remain units for the enlarged wheel. The normalized row
becomes L(g+1)-1, so every positive-depth row is multiplied by L.
This is a permanent height-3L example at cap 5L-1, not evidence about
actual consecutive primes. Larger prime gaps and the overlapping
shallow obstructions of Chase–Hunter–Tao remain the arithmetic target:
https://arxiv.org/html/2607.08712v1#S1.SS4

## Geometry shared with the four-zero tile

Writing T(z)=z(z+1)/2, the grid is
T(i-1)-T(j-1)=(i+j-1)(i-j)/2. The four central cells are precisely
the two factor-zero types at the marked square; on the sphere the
quadratic T is the quotient by z↦-1-z, branched at -1/2 and infinity.
Its affine half-lattice normalization is (2z+1)^2=1+8T(z).
For each nonnegative integer n this gives the Pythagorean identity
(2n+1)^2+(4T(n))^2=(4T(n)+1)^2 (nondegenerate for n≥1).
One operation adds another triangular wedge,
P_s(n)=n+(s-2)T(n-1); the other applies a prefix sum, raising
the dimension of the simplex count. In the difference automaton the
single defect in an otherwise constant binary row is copied with Pascal
multiplicities. The present theorem supplies a concrete condition
under which a *bounded integer* tape actually reaches that binary model.
