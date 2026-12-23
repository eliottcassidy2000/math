# Reversing the middle realizes Pollock corrections and restores three ternary choices

**PROVED.** On each offset branch indexed by \(a=3,10,31\), there
are exponentially many distinct actual parent counts at increasing
lengths for which subtracting \(F(a)=45a(3a+1)/2-1\) gives the
ordinary Hamiltonian path count of a second strong one-apex
tournament. Each second parent supports **three consecutive odd**
outputs by an edit adding at most two vertices. Their corrections
to three times the new parent represent all three residues modulo
three. In particular the intervening multiple of three is useful.

**OPEN.** This does not connect the three designated values of
\(a\) by consecutive edits. The corrected families are thin. For
arbitrary targets, proving the necessary intermediate counts have
suitable representations remains the obstruction.

## A difference that becomes linear on reversal

Write \(G(b)\) for the count on a transitive chain with an apex
beating exactly the one sites. A bar denotes reverse complement,
\(w^R\) ordinary reversal, and \(\nu\) binary value. Use positive
integer names for unpadded binary strings. Set
\[
 C(X,w,Y)=G(X\,w\,\overline Y),\qquad
 D(X,Y)=G(X)-X+G(Y).
\]
All four outside integers below have prescribed parities, with
\(X,U\) odd and \(Y,V\) even. For a nonempty middle of length \(n\)
put \(z=\nu(w),\ t=\nu(w^R)\). Then
\[
 C(X,w,Y)=X(Y+1)2^n+D(X,Y)+Yz-Xt+G(w)-1-w_1.             \tag{1}
\]
Indeed the [weighted inversion formula](chan-pak-two-recursions-and-exact-counts.md)
counts each one before a zero at distance \(d\) with weight
\(2^{d-1}+[d=1]\), in addition to a baseline one.
Crossing the first seam gives \(X(2^n-1-t)+1-w_1\), crossing
the second gives \(Yz\), and crossing both gives \(XY2^n\).
The suffix alone has count \(G(Y)\) by duality.
Also
\[
 G(w)-G(w^R)=z-t+w_1-w_n .
\]
In the difference each pair contributes the weight times
\(w_i-w_j\). The powers of two sum to \(z-t\) and the adjacent
terms telescope. These are the two cancellations needed in (1).

For positive odd \(p,q,r,s\) put
\[
     X=pr,\quad Y=qs-1,\qquad U=qr,\quad V=ps-1,
\]
with \(Y,V>0\). The products \(X(Y+1)=U(V+1)\) agree. Thus
\[
 \boxed{ C(X,w,Y)-C(U,w^R,V)
       =D(X,Y)-D(U,V)+(r+s)(qz-pt). }                     \tag{2}
\]
This also holds for the empty middle, since the seam there has
no adjacent bonus. Using the *same* word on both sides would
leave \((q-p)(sz+rt)\), which for \(p\ne q\) vanishes only on
an all-zero middle. The reversal creates the freedom.

## Three explicit outside choices, one recursive middle

Take \((p,q)=(5,7)\). The table is a finite integer certificate.

| \(a\) | \(r\) | \(s\) | \(D(X,Y)\) | \(D(U,V)\) | prefixes of \(U,V\) |
|---|---:|---:|---:|---:|---|
| 3 | 532723 | 1258165 | 3445963 | 3445289 | 1110, 1011 |
| 10 | 3268491 | 7761181 | 21352895 | 21345921 | 1010, 1001 |
| 31 | 631909583 | 375805273 | -1156238307 | -1156303871 | 1000, 1101 |

In each row \(X,Y\) begin with the binary expansions of
\(192a+74,320a+115\), respectively. Thus \(C(X,w,Y)\) is an
actual offset parent on the [Pollock ladder](chan-pak-pollock-and-the-ternary-ladder.md),
with the extra outside digits absorbed in the unrestricted middle.
The differences of the two \(D\) columns are \(674,6974,65564\),
exactly \(F(a)\). These data can be found by matching the two
one-variable expressions
\[
 G(5r)-5r-G(7r)+7r
   = F(a)-G(7s-1)+G(5s-1)
\]
under the prefix requirements. They are independently checked by
scanning a binary word with count initially one and prefix initially
zero. For each zero add the current prefix plus its parity, then
read the next bit into the prefix by doubling and adding.

For \(m\ge1\) take any palindromic string of \(m\) bits
\(e_0,\ldots,e_{m-1}\). Let \(w\) have length \(n=3m+3\) with value
\[
                   z=35\sum_{j=0}^{m-1} e_j 8^j.
\]
The ones of \(35=(100011)_2\) occupy three different residue
classes modulo three in bit position, so these shifted copies
do not carry. Reversing all \(n\) bits gives
\(t=49\sum e_j8^j\), since \((110001)_2=49\).
Consequently \(7z=5t\) and
\[
             C(X,w,Y)-F(a)=C(U,w^R,V).                    \tag{3}
\]
Both words begin with one and end with zero, so both boards
are strong. This holds simultaneously for all three rows.

The \(2^{\lceil m/2\rceil}\) corrected counts in each row are
distinct. Indeed the variable linear part of (1) is
\((7s-7r-1)z\). The product estimate from the
[Pollock ladder](chan-pak-pollock-and-the-ternary-ladder.md)
gives \(|G(w)-z(1-(1+t)/2^n)|\le n\), also for padded words
by the same inversion expansion. On \(t=7z/5\) the product
has derivative of absolute value at most one over the admissible
range. Two different palindromes have largest differing index
\(j\ge(m-1)/2\) and hence \(|\Delta z|\ge30\cdot8^j\).
Thus \(|\Delta(G(w)-w_1)|\le |\Delta z|+2n+1\) cannot cancel
the linear difference in any row.

## Three actual edits of one induced parent

Use the [single-triangle identity](chan-pak-flexible-triangle-endpoints.md).
On either reading \(b,\bar b\) of a strong parent, replace 01 or
10 by an ordinal block consisting of a directed triangle on which
the apex wins one or two comparisons, respectively. Write
\(P\) for the preceding binary prefix, \(I=P\bmod2\), and
\(J\) for the indicator that the next bit is zero. The counts
are \(3G(b)+d\) with
\[
          d(01)=3P+2-I-2J,\qquad d(10)=-3P-4+I+2J.
\]
A leading zero may first be prepended as a source, preserving
\(G\). Thus on a word beginning 10 the replacement of the
padded prefix \((01)0\) has **zero** correction. It retains the
original first vertex by keeping one beaten triangle site.
Ordinary replacements retain an oriented edge with the required
apex comparisons. For the right reading reverse all arcs back
afterwards. Each result contains the very same parent as an
induced board, with one or two extra vertices. Strong connectivity
follows from the first block receiving an arc from the apex and
the last sending one back, since each block is internally strong.

Use disjoint endpoint bits. L and R identify the reading.
Parentheses indicate the pair replaced, including a prepended
zero wherever needed.

| left | right | three edits in order | \(d\) | open product range |
|---|---|---|---|---|
| 100 | 1010 | L(10)0, L(01)0, R1(01)0 | \(-2,0,2\) | \((5/16,55/128)\) |
| 100 | 11 | L(10)0, L(01)0, R(01)1 | \(-2,0,2\) | \((3/8,5/8)\) |
| 1011 | 11 | L(01)0, R(01)1, L1(01)1 | \(0,2,4\) | \((33/64,3/4)\) |

The three corrected words in (3) use the third, first and second
rows respectively, reading the first two in reverse complement.
The counts increase by exactly two between edits.

## What survives iteration

The product ranges multiply the open prefix intervals for the two
normalized addresses. They cover \([1/3,2/3]\) with uniform interior
slack. The real-scale and free-slot arguments of
[flexible triangle endpoints](chan-pak-flexible-triangle-endpoints.md)
apply unchanged to these three rectangles. Those arguments require
only a finite cover with interior slack to fix the high prefixes,
then prescribe \((G-1)/2\bmod M\) in low slots. In particular, for
every large odd target \(N\), choose a rectangle at scale \(N/3\)
and the unique correction \(d\) in its row congruent to \(N\bmod3\).
The desired parent \(h_*=(N-d)/3\) is odd. For \(1\le M\le N^\delta\)
with some sufficiently small absolute \(\delta>0\), there is a parent
in the row with \(G\equiv h_*\bmod 2M\) and
\(|G-h_*|\ll N^{2/5}\). Its selected output is \(N+6Mj\),
\(|j|\ll N^{2/5}/M\). These flexible parents need not satisfy (3).

**PROVED in the arithmetic relaxation.** At step \(i\), write the
three corrections as \(2(u_i+e_i)\) for \(u_i=-1\) or 0 and
\(e_i=0,1,2\). For any fixed schedule the distinct accumulated
corrections after \(k\) steps form exactly
\[
     2\sum_{i=0}^{k-1}3^{k-1-i}u_i + 2\{0,1,\ldots,3^k-1\}.
\]
This follows by ordinary ternary expansion. All \(3^k\) residues
occur once. Even keeping the real-scale test, a single row schedule
works for all digit choices from a sufficiently large starting
integer \(h\). Choose the row at each nominal scale \(3^ih\),
normalizing by a power of two into \([1/3,2/3]\) with uniform
slack in the row. The true arithmetic value differs by at most
\(2(3^i-1)\), a relative error below \(2/h\). Hence the same
normalizations work at every depth. The
[earlier twelve-pair obstruction](chan-pak-composite-parents-at-repeated-descent.md)
imposed a lower correction two modulo three on each pair. It
excludes the zero correction used here.

**FINITE-EXACT.** A full two-step example starts at 1291 on
10110011000. The third row gives 3873, 3875, 3877, realized again
on 1001001110100, 1000111100100, 1000001001000 respectively.
The second row on each gives all nine odd counts from 11617
through 11633. The verifier also exhibits a ten-step chain starting
at 73. These resets identify equal integer path counts, with
permission to rebuild the board between steps.

Run `python3 04-computation/experiments/chan_pak_expanded_ternary_carries.py`.
The [verifier](../04-computation/experiments/chan_pak_expanded_ternary_carries.py)
checks the outside certificates, all middle words through length
eight in (2), all palindromes through ten bits in (3), and each
edit row on arbitrary middles through length five. An independent
path count splits paths at the apex and enumerates local orders
and splits within every block.

**OPEN.** A full ternary residue tree of numerical corrections
does not give a tree of realizable parents. In particular the
coefficient of \(3^k\) is still prescribed by the starting count.
Neither the prefix test nor the free-slot congruences force that
coefficient to equal the required one. Chan–Pak remains open here.
