# Changing the Pollock correction one pair of paths at a time

**PROVED with a finite cover.** Fix arbitrary positive binary guards
\(A,B\) and any even integer \(E\). There are strong one-apex tournaments
with word \(A\,w\,\overline B\) and ordinary path count \(G\) such that

* \(H=G-E\) is the count of a second strong one-apex tournament.
* This second tournament admits **three edits**, each adding at most
  two vertices, yielding either \(3H-2,3H,3H+2\) or \(3H,3H+2,3H+4\).
* There are exponentially many distinct such \(G\) as a function
  of the allowed word length, with \(A,B,E\) fixed.

In particular this applies to both input families in the
[Pollock ladder](chan-pak-pollock-and-the-ternary-ladder.md)
at **every rung**. Indeed \(a=3,10,31,94,\ldots\) alternates
between 3 and 2 modulo 4, so \(F(a)=45a(3a+1)/2-1\) is even.
This parity condition is necessary by oddness of the path counts.
The corrected board can change guards. There is no assertion
that a prescribed \(G\) can be used, that the three outputs again
satisfy the input hypotheses, or that all large primes are covered.

**FINITE-EXACT.** For the four published two-level examples even the
prescribed \(G\)'s work. Both \(H,H+2\) and \(9H,9H+2\) have
two-vertex replacement witnesses. These use a separate construction
at the end of this note.

## An integer lost by the forward and reverse addresses

A word gives the wins of an apex against a transitive chain. Let
\(z(w),t(w)\) be its forward and reversed binary values, retaining
the indicated length. A bar means reverse complement. Write
\(1+f(w)\) for the count and
\[
 b(w)= f(w)-z(w)+(z(w)\bmod2)
 =-\sum_{i<j}w_i w_j(2^{j-i-1}+[j=i+1]).
\]
The [weighted inversion rule](chan-pak-two-recursions-and-exact-counts.md)
gives this by summing weights to all later sites and subtracting
the weights going to ones. In particular reversal preserves \(b\) and
\[
 b(uv)=b(u)+b(v)-z(u)t(v)-u_{\rm last}v_{\rm first}.             \tag{1}
\]
For positive \(X,Y\), \(Y>1\), read integers as ordinary binary words.
Take \(w\) beginning and ending in zero. The count for
\(X\,w\,\overline{Y-1}\) is
\[
 C(X,w,Y)=XY2^{|w|}+D(X,Y)+Yz(w)-Xt(w)+b(w),
 \quad D(X,Y)=1+b(X)+f(Y-1).                                 \tag{2}
\]
Indeed the exponential weights crossing from \(X\) into \(w\)
contribute \(X(2^{|w|}-1-t(w))\), with bonus \(X\bmod2\).
The weights into the right guard add
\((X2^{|w|}+z(w))(Y-1)\) and there is no second bonus.
The right guard's own \(f\) is \(f(Y-1)\) by arc reversal.
All these boards are strong by the cycle through the full chain.

For one pair of odd integers \(p,q\) put
\(X'=qX/p,\ Y'=pY/q\), choosing divisible inputs.
Use blocks \(u,v\) of equal length starting and ending in one with
\[
      p z(v)=q z(u),\qquad q t(v)=p t(u),\qquad b(u)-b(v)=2.   \tag{3}
\]
The two products \(z(u)t(u)\) and \(z(v)t(v)\) agree **exactly**.
For example, with \(p=41,q=37\) the following two hexadecimal
integers give 63-bit blocks, without a leading zero.
~~~
u = 714ebeb1811145b3
v = 6640d18d7479bbc7
~~~
Equation (3) is checked by binary multiplication and the pair sum.
A way to search for such pairs is to read bit pairs \(i,j\) from
low to high and update two integer carries by
\[
 (c,e)\longmapsto ((c+pj-qi)/2,\ 2e-pi+qj).
\]
Start and finish at \((0,0)\), keeping both carries strictly between
\(-q\) and \(p\). The first recurrence reads the forward equation.
The second reads the reversed equation backwards. Test the pair sum
on returns. The proof uses only the exhibited pairs.

The reversed exchanged pair \(v^R,u^R\) has defect difference \(-2\)
for the same ratio. Reversing without exchanging the two words
gives \(+2\) for the reciprocal ratio. Concatenate any sequence of
positive pairs, negative pairs, and matched zero bits, with zeros
at the two ends. Write \(w,w'\) for the resulting words. The two
linear equalities in (3) continue to hold. All crossing terms in (1)
agree, including the adjacent bonuses. Therefore
\[
 C(X,w,Y)-C(X',w',Y')=
 D(X,Y)-D(X',Y')+2(n_+-n_-).                              \tag{4}
\]
Here \(n_\pm\) are the two block counts. Inserting a zero at the
left of both middles doubles the terms containing \(2^{|w|}\)
and \(t(w)\) in (2), leaving the other terms unchanged. This gives
a binary scaling operation preserving the exact difference. The
signed pairs let us change that difference by two.

The constant difference in (4) is even, by taking both middles zero.
Thus \((E-D(X,Y)+D(X',Y'))/2\) specifies how many signed blocks
to use. This method can have high cost in word length, linear in
the absolute value of this integer.

For distinctness, take a fixed string \(P\) of the required blocks
and set \(w=0Z0P0^l\), with the matching replacements in \(w'\).
Here \(Z\) consists of \(n\) positive and \(n\) negative blocks
in any order. Put \(r=|Z|\), \(l=r+\operatorname{bitlength}(X)+2\).
The two first components of the signed blocks differ by (3), since
otherwise \(v=u^R\) would have the same defect. Thus the
\(\binom{2n}{n}\) choices give distinct \(z(Z)\). The terms depending
on \(Z\) in (2) are
\[
 (Y2^{1+|P|+l}-t(0P))z(Z)-2X t(Z)+b(Z).
\]
The first coefficient exceeds \((2X+1)2^r\), whereas the remaining
two terms vary by less than this, since \(-2^r<b(Z)\le0\).
This proves the distinct-count assertion.

## Six ratios force three choices after the subtraction

For fixed ends we may also prescribe one of three useful prefix
pairs for \(X',Y'-1\), in either order. The pairs are
\((100,1010),(100,11),(1011,11)\).
The following finite check is small enough to use closed intervals.
Take \(p,q\) from
\[
 (41,37),(125,103),(209,139),(181,173),(349,207),(229,185)
\]
or their reciprocals. The [checker](../04-computation/experiments/chan_pak_pollock_parent_witnesses.py)
gives the six hexadecimal certificates of (3), of lengths 39 to 71.
Write \(\alpha=A/2^{\ell(A)},\ \beta=B/2^{\ell(B)}\) with
\(\ell\) the binary length. Subdivide \([1/2,1]^2\) into
\(128^2\) closed cells of side \(1/256\). On **each whole cell**
some ratio sends \((\alpha q/p,\beta p/q)\), after independent
scaling by \(1/2,1,2\), into one of the named prefix rectangles
with slack \(>10^{-6}\) on all sides. A prefix \(s\) represents
\([z(s),z(s)+1]/2^{|s|}\). The certificate uses rational endpoint
comparisons and a union of Cartesian products, covering all 16,384 cells.

Take \(X\) the first multiple of \(p\) at least \(2^{30}A\), and
\(Y\) the first multiple of \(q\) strictly above \(2^{30}B\).
Then \(X,Y-1\) start with \(A,B\) respectively. Dividing \(X',Y'-1\)
by the corresponding powers \(2^{30+\ell(A)},2^{30+\ell(B)}\)
and applying the selected scalings changes the two ideal coordinates
by at most \(2\cdot349/2^{31}<10^{-6}\). This proves the desired
prefix condition for actual integers. Any extra digits between
the fixed guards and \(w\) belong to the unrestricted original middle.

For clarity, the [single-triangle formula](chan-pak-flexible-triangle-endpoints.md)
on the left reading or the reverse-complement right reading gives
\(3H+3P+2-I-2J\) on replacing 01, and
\(3H-3P-4+I+2J\) on replacing 10. Here \(P\) is the preceding
integer, \(I=P\bmod2\), and \(J\) indicates a following zero.
A leading zero can be added first as a source. The following edits
use parentheses for the pair being replaced, including that zero
when needed.

| Left and right prefixes | Edits in order | Corrections |
|---|---|---|
| 100, 1010 | L(10)0, L(01)0, R1(01)0 | \(-2,0,2\) |
| 100, 11 | L(10)0, L(01)0, R(01)1 | \(-2,0,2\) |
| 1011, 11 | L(01)0, R(01)1, L1(01)1 | \(0,2,4\) |

The triangle has one or two apex wins, respectively. It contains
the required oriented pair, so the parent survives as an induced
board. Every inserted triangle is internally strong. The apex
reaches the first block and is reached from the last, giving strong
connectivity.

## A shorter 3:5 language on the published guard pairs

For all eight choices of ends in the four published rows, the
checker lists \(X,Y\) with \(p=5,q=3\) such that
\(D(X,Y)-D(X',Y')\) already equals the appropriate \(F\).
Use arbitrary concatenations of 0 and
\(u_k=1110\,1^k\,0001\), \(k\ge0\), with exterior zeros. Replace
each nonzero block by its own reversal. Indeed
\(z(u_k)=240\cdot2^k-15,\ t(u_k)=144\cdot2^k-9\).
The address identities hold and every defect change is zero.
Thus the **same** middle language works simultaneously for all eight
corrections. This shorter variant does not impose the three edit
prefixes or identify counts across levels.

## Both successor pairs at the actual numerical examples

The following separate witnesses apply to the exact words of the
[original table](chan-pak-pollock-and-the-ternary-ladder.md).
For each row \(H=G-F(a)\) and \(H'=G'-F(3a+1)\).

| \(a\) | \(H\) | \(H'\) | \(H'-9H\) |
|---:|---:|---:|---:|
| 3 | 715741481 | 6441673331 | 2 |
| 10 | 27080067369 | 243720606323 | 2 |
| 31 | 7741028031 | 69669252281 | 2 |
| 94 | 17930549419513 | 161374944775617 | 0 |

For **each** row there is a pair at \(H,H+2\) and another at
\(9H,9H+2\). Each pair shares a labeled induced board after deleting
two specified vertices. Between levels only the count is identified.
Use a left chain tagged by \(x\), an ordinary core of size 6 to 8,
and a right chain tagged by \(\overline y\), with all interblock arcs
forward. One common apex beats the tagged sites. The first site
is tagged and the last untagged, guaranteeing strong connectivity.
The checker gives \(x,y\), both core masks and both tag masks, and
the deletion mask for each pair.

The search grouped cores using the
[ordinal transfer](../05-knowledge/results/chanpak_literal_square_shells_20261128/README.md).
For fixed flank parities the count has the form
\(qxy+tx+cy+h(f(x)+f(y))+k\). Match cores on the four coefficients
and seek constant difference two. For fixed \(x\) the equation for
\(y\) is \((qx+c)y+h f(y)=R\). Since \(0\le f(y)\le y\),
only integers between \(R/(qx+c+h)\) and \(R/(qx+c)\) need testing.
This search need not be exhaustive. The independent replay counts
all paths directly by splitting at the apex. For each ordinary block
it enumerates, by subset dynamic programming, the ordered pair of
paths on complementary subsets, remembering only the tags at their
apex-facing ends. It checks that deleting the indicated two sites
leaves identical orientations.

    python3 -B 04-computation/experiments/chan_pak_pollock_parent_witnesses.py
    python3 -OB 04-computation/experiments/chan_pak_pollock_parent_witnesses.py
