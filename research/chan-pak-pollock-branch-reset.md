# A two-step reset by reversing the split triangle contacts

**FINITE-EXACT.** Four width-24 constructions realize all eight strings
in \(\{0,2\}^3\) on the ladder \(3,10,31\). In each construction an
actual output at the first step equals the ordinary parent count of the
second, and an output of the second equals the ordinary parent count of
the third. The third stage returns to the first type of board. At each
of the three stages the corrected parent and **both** corrected outputs
also have explicit tournament realizers. This holds independently for
two corrections. One subtracts the original Pollock layer \(F(a_k)\)
at every rung. The other starts at \(F(3)=674\) and tracks the signed
triangle contacts to obtain the exact recursion \(X'=9X+d\).

**PROVED.** This reset has a finite lifetime from any fixed first
width. Even if the width is allowed to change, this particular sequence
of endpoint patterns forces the width to stay fixed. A fractional
part obstruction then bounds the number of exact equalities.

## The two endpoint patterns

Use the [binary collapse identity (2)](chan-pak-binary-collapse-of-triangle-blocks.md).
A word encodes the wins of one apex over a transitive spine. Denote
its ordinary path count by \(G\) and reverse complement by a bar.
For each row of the table, form the parent
\[
                 P\,s\,g\,w\,g\,\overline{Q\,t},
\]
with \(P,Q\) in unpadded binary, \(r\ge1\), \(i=r\bmod 2\), and
arbitrary middle word \(w\). On this parent expand the two pairs of
\(s\) to adjacent directed triangles, with the binary value of each
pair giving its number of apex wins. On the reversed complement
instead expand the pairs of \(t\), then reverse the tournament back.

| type | \(P,Q\) | \(s,t\) | \(g\) | \(c\) |
|---|---|---|---|---|
| \(+\) | \(3r+2,5r+3\) | 0101, 1001 | 0 | \(135r+98-3i\) |
| \(-\) | \(3r,5r+1\) | 1010, 0110 | 1 | \(-135r-40+3i\) |

The two outputs are \(9G+c\) and \(9G+c+2\). The first row is the
old offset branch. For the second, substitution into the collapse
identity with general prefix \(p\), parity \(j\) and indicator \(z\)
that the following bit is zero gives the corrections
\[
    1010:\ -45p-40+3j+6z,\qquad
    0110:\ -27p-14-3j+6z.
\]
For instance the two reversed digits for 1010 each lose one, the
prefixes being \(p,4p+2\). The within-block terms total \(-24\)
after multiplication by nine, and the three boundary terms give
\(3j+2+6z\). For 0110 the two digits gain one then lose one on
\(p,4p+1\), the within-block terms sum to \(-6\), and the boundary
terms give \(-3j+1+6z\). Now take \((j,z)=(i,0),(1-i,1)\)
respectively. This proves the claim. The earlier
[one-step restriction](chan-pak-pollock-and-the-ternary-ladder.md)
treated only the two positive-slope patterns.

## Why the branch returns

Let \(a_k=(7\cdot3^k-1)/2\), use \(+\) at even indices and \(-\)
at odd indices, and set
\[
      r_k=\lfloor a_k/2\rfloor,\qquad x_k=(2a_k+1)/4.
\]
Thus \(r_k=1,5,15,47,\ldots\) is always odd, and
\(x_k=r_k+3/4\) or \(r_k+1/4\), respectively. Tripling \(x_k\)
takes the integer part to \(3r_k+2\) or \(3r_k\). In particular both
members of each pair \((a_k,a_k+1)\) enter via their sum \(4x_k\).
Writing the parent as \(A\,w\,\overline B\), the outside words have
integer values

| type | \(A,B\) | \(c\) |
|---|---|---|
| \(+\) | \(96x+2,160x-5\) | \(135x-25/4\) |
| \(-\) | \(96x-3,160x+4\) | \(-135x-13/4\) |

Both rows have leading product \(15360 x^2\). The change \(x\mapsto
3x\) therefore matches multiplication of the leading term by nine
with no change in binary width.

For the additive correction put \(C_0=F(3)\), using
\(F(a)=45a(3a+1)/2-1\) from the Pollock construction, and set
\(C_{k+1}=9C_k+c_k\). The first values are
\(674,6296,55952,505688\). In particular \(C_1\ne F(10)\).
At any exact match \(G_{k+1}=9G_k+c_k+d_k\), subtraction gives
\[
                 X_{k+1}=9X_k+d_k,\qquad X_k=G_k-C_k.
\]
The same correction applies to both choices \(d_k=0,2\).

If we keep the Pollock polynomial throughout, set \(Y_k=G_k-F(a_k)\).
Using \(F(3a+1)-9F(a)=270a+98\), the actual recursion becomes
\[
 Y_{k+1}=9Y_k+d_k-e_k,\qquad e_k=270a_k+98-c_k.
\]
The first three values of \(e_k\) are \(678,3510,6348\). In particular
the gap between these two corrections is independent of all choices
of middle words and digits.

## Actual counts

Here the three words in each row are encoded as decimal
integers to be read in exactly 24 binary places, including leading
zeros. Each row uses three different parents. The two choices
\(d_0,d_1\) specify which of their outputs match the next parent
count exactly.

| \(d_0,d_1\) | \(w_0\) | \(w_1\) | \(w_2\) | \(X_0\) | \(X_2\) |
|---|---:|---:|---:|---:|---:|
| 0,0 | 8982268 | 2501342 | 7559771 | 788957064665 | 63905522237865 |
| 0,2 | 13779209 | 8086681 | 14821884 | 789372265911 | 63939153538793 |
| 2,0 | 8910642 | 1218705 | 1204515 | 788786468635 | 63891703959453 |
| 2,2 | 16470639 | 5895283 | 6983037 | 788973050439 | 63906817085579 |

The [checker](../04-computation/experiments/chan_pak_pollock_branch_reset.py)
specifies a tournament for each \(X_0\) and each \(9X_k+2\),
\(0\le k\le2\), in its four certificate rows. A core consists of
binary words \(u,\overline v\) separated optionally by a four-vertex
tournament. Its mask lists reversed forward edges on vertices
\(0,1,2,3\) in lexicographic order, low bit first. The wins mask
lists sites beaten by the apex. Products denote ordinal sums, where
every path must traverse the two components in order. Thus the lower
corrected output \(9X_k\) is realized by appending two directed
triangles to a realizer of \(X_k\).
The checker also lists all 24 realizers for \(9Y_k-e_k+d\) in
its function `pollock_outputs`. Each \(Y_0=X_0\), and the chosen
Pollock output of each of the first two stages realizes the next
Pollock parent exactly.

One can search for a matching chain by hashing each successive
set of ordinary counts against the preceding outputs. The following
formula uses only the width and two binary readings of each candidate.
Let \(f=G-1\), \(M=2^{|w|}\), and let \(\nu\) denote binary value.
For nonempty \(w\), weighted inversion counting gives
\[
 G(Aw\overline B)=1+f(A)+f(w)+f(B)+ABM
   +A\nu(\bar w)+B\nu(w)+[A\text{ odd}][w_1=0]
   +[B\text{ odd}][w_{|w|}=1].
\]
The \(ABM\) term doubles once per new middle position. The two
last bonuses correct precisely the adjacent inversions at the cuts.

The checker computes counts directly by splitting at the apex. The
two sides traverse blocks in increasing order. For each block
enumerate a permutation and a cut, giving its portions on each
side. Discard invalid internal arcs, require the first nonempty
right portion to begin with an apex win, and remember whether the
latest nonempty left portion ends with an apex loss. At completion
accept also empty sides. This enumerates each path once. The ordinary
parents are checked independently by binary prefix doubling.
The reproduction command from the repository root is

```sh
python3 04-computation/experiments/chan_pak_pollock_branch_reset.py
```

Consequently the corrected terminal residues modulo \(729\) include
\(0,2,18,20,162,164,180,182\). The first two digits select the seed,
so this shows eight strings across four seeds. Equality transfers
path counts between different tournaments. The common two-vertex
replacement applies on the original boards. The corrected realizers
are separate certificates at the corresponding heights.

## The width obstruction

**PROVED.** If there are \(k\ge1\) successive exact matches starting
at \(a_0=3\), with these prescribed signed endpoints and arbitrary
middle words of initial width \(m\), then
\[
                       3^k < 80000\,2^m.
\]

Write \(M=2^m\) as before.
The [binary recurrence](chan-pak-two-recursions-and-exact-counts.md)
gives \(0\le f(w)\le\nu(w)\) by induction, since \(f\) is even.
The weighted inversions crossing a cut between \(u,v\) contribute
\(\nu(u)\nu(\bar v)\) plus at most one adjacency bonus. Splitting
the parent at the two boundaries of the middle word gives
\[
 ABM\le G\le ABM+(A+B+1)M+2.
\]
This also covers empty middles. From the table, with \(x\ge7/4\),
each of \(G\) and \(G+(c+d)/9\) lies within \(1300 Mx\) of
\(15360 Mx^2\). For example the product error is bounded by
\((960x+15)M\), the rest by \((256x+9)M+2\), and
\(|c+d|/9\le17x\). This is less than five percent in total. At
a match, tripling \(x\) compensates for the factor nine. The two
width factors must coincide because distinct powers of two have
disjoint five-percent intervals.

With this common \(M\), put
\[
 R_+(x)=15360Mx^2-45x/4+119/160,\qquad
 R_-(x)=15360Mx^2+45x/4+71/160.
\]
Substitution gives \(R_{\mp}(3x)=9R_{\pm}(x)+c_{\pm}(x)\).
The preceding error estimates also give \(|R-G|\le1300Mx\)
by replacing the final \(17x\) bound by \(12x\).
Writing \(R_j\) for the corresponding evaluation at \(x_j\) yields
\[
 R_0-G_0=\sum_{j=0}^{k-1}\frac{d_j}{9^{j+1}}
                   +\frac{R_k-G_k}{9^k}.
\]
The fractional part on the left is \(9/160\). The sum on the
right lies in \([0,1/36]\cup[2/9,1/4]\), according to its first
digit. The gap is at least \(9/160-1/36=41/1440\). Hence
\(3^k\le1300 M(7/4)1440/41<80000M\), as claimed.

**OPEN.** This leaves variable initial widths as depth grows, and
other endpoint patterns. The finite certificates supply neither
all required digits nor a way to prescribe the quotient beyond
them, so they leave the Chan–Pak conjecture open.
