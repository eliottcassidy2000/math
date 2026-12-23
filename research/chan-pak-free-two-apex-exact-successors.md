# One reversed edge realizes every even difference in strong tournaments with two marked apices

**PROVED, with a seven-vertex finite certificate.** For every even integer
\(E\) there is a pair of strongly connected tournaments on the same
\(O(\log(2+|E|))\) vertices, differing only in the direction of the edge
between two distinguished vertices, with Hamiltonian path counts differing
by exactly \(E\). The rest of the tournament consists of two chains with
a fixed seven-vertex block in between. A second construction gives exactly
\(+2\) uniformly over all four-letter input words, at a cost of **two**
chain sites per free letter. There is a matching worst-case length
obstruction for the second chain in that construction.

The [prefix trade](chan-pak-two-apex-prefix-transport.md) has gain six at
one site per free letter. The [terminal identity](chan-pak-two-apex-terminal-responses.md)
has a gain of two after subtracting two gains. Here we require an actual
difference of two ordinary counts and allow a nontransitive interior.

## Ordinary vertices, apices and counts

Use three ordinary blocks \(P,D,\bar Q\), with all arcs between them
going forward in that order. The arms are nonempty transitive words.
Letter \(2u+v\) records the win bits of apices \(a,b\) respectively at
a site. The bar reverses the word and replaces each letter \(d\) by
\(3-d\) without swapping the apices. On \(D=\{0,\ldots,6\}\) the last
five vertices form the cyclic five (each beats the next two cyclically).
All five beat 1 and 0, and 1 beats 0. The win masks of \(a,b\) on \(D\)
are \(A=13,B\) in decimal with bit zero at vertex zero. Use the following
table.

| \(B\) | 49 | 21 | 41 | 13 | 37 | 73 | 97 | 69 | 25 |
|---|---|---|---|---|---|---|---|---|---|
| \(g_B\) | 0 | 2 | 4 | 6 | 8 | 10 | 12 | 14 | -2 |

Write \(H_+,H_-\) for the counts of spanning directed paths in the orders
of the **edge** \(a\to b,b\to a\), with no restriction on path endpoints
or the order of apices in the paths. If \(P,Q\) begin with the same
nonzero letter then both tournaments are strong. One apex beats the
first ordinary site and loses to the last, enclosing a spanning ordinary
path in a directed cycle. The other apex has both wins and losses on
that cycle.

Read the two rows of \(P\) as binary integers \(x,y\), most significant
bit first. Use \(p,q\) for \(Q\). As in the
[chain calculation](chan-pak-four-letter-quotients.md), put
\[
 B_0(u,v)=v_1+\sum_{i<n}(1-u_i)v_{i+1}
             +\sum_{i<j}2^{j-i-1}v_i(1-u_j),\qquad
 R(P)=B_0(u,v)-B_0(v,u).
\]
With the apices consecutive in order \(a,b\), the first expression
counts splits of the chain before and after the pair, with a nonempty
after part. Either all sites follow, the parts meet at a cut, or the
first site after has index \(i\) below the last index \(j\) before.
In the third case there are \(j-i-1\) free decisions.
In particular \(|R(P)|\le 2^n-1\) for \(n=|P|\).

## Exact transfer

With \(v_n,u_n\) from the last site of \(P\), the signed gain is
\[
\begin{aligned}
 d=H_+-H_-={}&g_B-6+6(v_n-u_n)+480(yp-xq)\\
             &+15(R(P)-R(Q))+183(y-x+p-q).                  \tag{1}
\end{aligned}
\]

**FINITE-EXACT.** There are 15 spanning paths on \(D\), three starting
at each of the five cyclic vertices, all ending at 0. There are 480
ordered path covers in two slots allowing empties. For each mask \(M\)
in the table, 183 covers have the first slot nonempty ending at an
apex loss for \(M\), and 183 have the second slot nonempty starting
at a win for \(M\). Let \(C(A,B)\) count covers satisfying both
conditions with the indicated masks. Then \(C(A,B)-C(B,A)=g_B-6\).
These constants can all be computed by listing \(7!\) permutations.
A path allows all eight cuts, a permutation with one backward step
allows just that cut, and all others allow none. The checker implements
this directly and also computes the full counts by subset recurrences.

**Proof of (1).** Only paths using the changed edge contribute. Split the
ordinary vertices into slots before and after the adjacent apices.
Classify by whether a site of \(P\) is after and whether a site of
\(\bar Q\) is before.

* If both occur, the start after is in \(P\) and the end before in
  \(\bar Q\). For order \(a,b\) the two endpoint sums give \(y,p\).
  For order \(b,a\) they give \(x,q\). Every cover of \(D\) is allowed.
* If only \(P\) crosses, a nonempty first slot of \(D\) gives \(183y\)
  in order \(a,b\), and an empty first slot gives \(15 B_0(u,v)\).
  Subtract the opposite order to get \(183(y-x)+15R(P)\).
* If only \(\bar Q\) crosses, reading backward gives
  \(183(p-q)-15R(Q)\). For the empty second slot of \(D\), the endpoint
  check uses \(Q\) with the order of the apices reversed.
* Otherwise, with both slots of \(D\) occupied we get \(g_B-6\).
  With the first slot empty, precisely six paths start at a win
  for either mask, giving \(6((1-u_n)-(1-v_n))\). With the second
  empty no path ends at an apex loss.

These cases exhaust the changed paths.

## An exact successor on a free word, and its cost

For **every** \(w\in\{0,1,2,3\}^n\) take
\[
                  P=Q=33w1,\qquad B=21 .
\]
Equation (1) cancels all growing terms, leaving \(d=2\). In fact the
table gives all nine gains with these same arms. Each height is
\(\Theta(9^n)\). For the lower bound use either apex order, put the
initial two 3s in the middle and final gaps and the last two 0s in
the first and middle gaps respectively. Put the fixed remaining sites
and a fixed path of \(D\) in the first gap. All \(2n\) sites of the word
and its reflected copy may independently be assigned to three gaps in
the **path count**. For the upper bound choose the gap of each site,
the apex order and an ordering of the seven exceptional vertices.
In the **input** only \(n\) letters are free. Thus these pairs realize
at most \(O(X^{\log_9 4})\) distinct lower counts through \(X\).

**Sharp worst case for the length of \(Q\).** Keep \(B=21\) and let
\(P=3^{n-1}1,\ n\ge2\). Every nonempty \(Q\) giving \(d=2\) has
\(|Q|\ge n\), even if no initial guard or strength condition is required.
Indeed \(x=2^n-2,y=x+1,\ R(P)=2^{n-1}-1\) directly. Put
\(f(P)=5R(P)+61(y-x)\), and similarly for \(Q\). Then
\[
          (d-2)/3=160(yp-xq)+f(P)-f(Q).                     \tag{2}
\]
For \(m=|Q|<n\), \(|f(Q)|\le66(2^m-1)\). If \(p=q\), then
\(f(Q)=0\) and \(yp-xq=p\), so (2) is positive. For \(p>q\) the
determinant is at least \(y\), again giving a positive result.
For \(p<q\), \(p\le 2^{n-1}-2\) and \(yp-xq=p-x(q-p)\le-2^{n-1}\).
Even \(f(P)+|f(Q)|\le71(2^{n-1}-1)+61\) cannot compensate.
The bound is attained by \(Q=P\). It applies to this block and edit,
and makes no claim of uniqueness of the minimizer.

## From address doubling to every even gain

Now read \(x,y\) from a nonempty word \(w\) itself. Take
\(P=w0^r1,\ Q=w0^s1\) with \(r,s\ge1\). Appending a zero doubles
both addresses and adds their old difference \(y-x\) to \(R\).
The final 1 after the zeros gives
\[
 R(w0^r1)=R(w)+(2^r-1)(y-x)+1+2^r y,\quad
 (x_P,y_P)=(2^{r+1}x,2^{r+1}y+1).
\]
In (1) the three variable terms thus have coefficients
\(-960x,\ 15(2y-x),\ 366(y-x)\) on \(2^r-2^s\). Hence
\[
 \boxed{d=g_B+9(44y-149x)(2^r-2^s).}                       \tag{3}
\]
Take \(r=2,s=1\). The offsets represent all even residues modulo 18.
Choose \(g_B\equiv E\bmod18\), set \(t=(E-g_B)/18\), then solve
\(44y-149x=t\) with \(0\le x<44\) using \(\gcd(44,149)=1\).
Add multiples of \((44,149)\) to \((x,y)\) until \(y>2x\).
Each addition raises \(y-2x\) by **61**. Both final coordinates
are \(O(1+|E|)\) and padding the smaller binary row with leading zeros
makes the first letter 1. Thus the two boards are strong and the
residual in (3) is exactly zero after subtracting the prescribed gain.
The order is logarithmic and the heights are at most
\(O((2+|E|)^{\log_2 9})\) by the three-gap bound.

## The Pollock corrections on one fixed mask

The [ladder](chan-pak-pollock-and-the-ternary-ladder.md) has
\(a=3,10,31,94,\ldots\) with \(a'=3a+1\) and corrections
\[
 F(a)=45a(3a+1)/2-1,\qquad F(a')=9F(a)+270a+98 .
\]
Here \(a\bmod4\) alternates between 3 and 2, so \(a(3a+1)/2\)
is odd. Thus \(F(a)\equiv8\bmod18\) throughout and **one mask
\(B=37\)** works. The exact integer to be supplied by \(44y-149x\)
satisfies \(t(a')=9t(a)+15a+9\), starting at \(t(3)=37\).

| \(a,a+1\) | \(w\) | \(H_+\) | \(H_-\) | \(F(a)\) |
|---|---|---:|---:|---:|
| 3,4 | 1033 | 521927743 | 521927069 | 674 |
| 10,11 | 1123213 | 1019165687287 | 1019165680313 | 6974 |
| 31,32 | 11302021 | 4196307184639 | 4196307119075 | 65564 |
| 94,95 | 1101022101 | 31638324380643 | 31638323782099 | 598544 |

**OPEN.** To subtract \(F(a)\) from a prescribed parent \(G\) in
the ladder, the upper count must equal \(G\). Formula (3) fixes the
difference and leaves the common additive part uncontrolled. In
particular the table supplies no chain of successive parent counts.
The [delay experiment](chan-pak-two-apex-pollock-staircase.md)
separates exact equality from simultaneous modular matching.


## Even independent arms cannot give coverage by this edit

**PROVED.** The following count applies even with many intervening blocks.
Delete the two ends of the reversed arc. Suppose what remains is an
ordered sum of groups (every arc between groups goes forward), all but
\(k\) **vertices** lying in singleton groups. Allow arbitrary tournaments
and arbitrary apex contacts within the larger groups, arbitrary group
positions and arbitrary total order. For each fixed signed gain, uniformly
in its value, the number of distinct ordered height pairs through \(X\)
is at most
\[
 X^{\rho+o(1)},\qquad \rho=\frac{5}{2\log_2 6}<0.968,
 \qquad \text{if } k\log(2+k)=o(\log X).                    \tag{4}
\]
In particular, even **unrelated** choices of the two arms, the seven-site
core and all its contacts miss almost all lower heights for gain two.
The same conclusion holds for any \(X^{o(1)}\) gains, including the
Pollock list through \(X\). This extends the
[bare spine bound](chan-pak-four-letter-quotients.md).

**Reduction.** Write \(h_i,K_i\) for ordinary one-path and ordered
two-slot counts of group \(i\). Then \(K_i\ge2h_i\) since either slot
may contain a full path. Remove initial groups with no apex win and
terminal groups with no apex loss, multiplying both heights by their
ordinary factors \(h_i\). The target gain after removal is fixed once
the factors are known. A singleton removed this way costs nothing.
Throughout this proof allow a factor \(M=2^{O(k\log(2+k))}\), which
may increase by constant powers. It bounds the product of all
non-singleton two-slot counts by listing permutations and cuts.

Fix the positions and data of the exceptional groups for now. Let
\(n\) count surviving groups, and assume \(n\ge2\). The first group
contains a win for some apex, the last a loss. The larger height is
at least \(2^{n-2}\). Choose one vertex per group with the indicated
extreme contacts. For distinct apices put the last vertex before the
adjacent apices and the first after, using the appropriate order.
For the same apex use it alone. All other representatives have two
choices. Paths lift injectively upon reinsertion of deleted vertices
since every vertex can be inserted at some legal cut. Thus \(n=O(\log X)\).
The cases \(n=0,1\) cost only \(O(M)\) pairs.

**A binary constraint across a cut.** Split after \(m=\lfloor n/2\rfloor\)
groups. On the left let \(x,y\) count two-slot covers whose second slot
starts at a win for \(a,b\) respectively. On the right let \(p,q\) count
covers whose first slot ends at a loss for \(a,b\) respectively.
As in (1), the paths with both specified slots occupied across the cut
give \(yp-xq\). In each other case one half goes entirely into one slot,
so
\[
                    |d-(yp-xq)|\ll M\,2^{n-m}.
\]
At least one of \(x,y\) is at least \(2^{m-1}\). Use just the first
winning vertex in the second slot of group one and split every later
group arbitrarily. Fix the left half and the right row of smaller
coefficient. The other row has an interval of length \(O(M)\) for
its integer reading. Its singleton bits are uniquely determined by that
reading. Indeed the coefficient of singleton \(i\) on the right is
\[
               \prod_{m<j<i} K_j\prod_{j>i} h_j .
\]
All contributions at exceptional endpoints are fixed. The coefficients
at least double in order, so distinct assignments give distinct integers.

**Delays.** Let \(t+1\) be the first prefix length allowing distinct
groups with wins for the two apices, using \(t=n\) if impossible.
Define \(s\) from the right by losses. Shorten if needed to
\(t+s\le n-2\), using equality when shortened. By reversal and
interchanging apices we can assume \(t\ge s\). Put
\(S=t+s,\ \ell=n-S,\ \delta=t-s\). Then
\[
                     X\gg 3^\ell 2^S .
\]
For \(S=n-2\) use the preceding two-choice bound. Otherwise choose
representatives in groups \(1,t+1\) to start the middle and final gaps
in a fixed apex order, and in groups \(n-s,n\) to end the first and
middle gaps. The two outer interiors each have two choices per site,
and the \(\ell-2\) others have three. Reinsert deleted vertices.

A restricted prefix of length \(j\le t\) has \(O(2^j)\) choices.
If the first group offers both wins all subsequent groups in that
prefix offer none. Otherwise one row, say \(v\), is zero throughout.
Likewise for the suffix. Taking \(j=\min(t,m)\) in the cut argument
bounds the number of inputs by \(O(M2^{3n/2-j})\).

There is a second bound \(O(M2^{2\ell+s})\). We need it only for
\(\ell<S\), where \(t\ge1\). Fix all groups after
the restricted prefix, and fix its last group too. When \(v=0\)
through the prefix, a free singleton bit \(u_i,\ i<t\), cannot affect
order \(a,b\). If it were the last site before the pair, the first
site after would have to be beaten by \(b\) within the prefix, impossible.
In order \(b,a\) it can serve as the first site after the pair. Its
coefficient in the count is
\[
              C\prod_{j<i}h_j\prod_{i<j\le t}K_j .
\]
Here \(C\ge1\) counts two-slot covers after the prefix with the first
slot empty or ending in a loss for \(b\). An empty extension of that
slot always works since the entire prefix beats \(b\). Thus these
coefficients at least double in reverse order. The gain determines all
remaining bits, giving the second bound by counting the middle and
restricted suffix. The case of a first group offering both wins has
no free bits to recover.

If \(\ell\ge S\), the first bound has exponent at most
\(1.5\ell+S-\delta/2+O(1)\) after removing \(M\).
If \(\ell<S\), the second gives \(2\ell+(S-\delta)/2\).
Both are bounded by \(\rho\log_2(3^\ell2^S)+O(1)\) on their respective
ranges by equality of the main terms at \(\ell=S\).

**Counting the data.** Only \(O(1)\) integers per exceptional group
are needed, regardless of its order \(r\). For each of two or three
slots tabulate ordered covers by the empty slots and both apex contact
letters at the first and last vertices of each occupied slot. Such
tables determine both heights by concatenation within slots. They
also determine the win and loss flags by putting a chosen vertex alone
in one slot. Each entry is at most \(r!\binom{r+2}{2}\), so the number
of possible lists of tables, including stripped factors and group sizes,
is at most \(M\). We may choose one genuine representative per table.
Positions among surviving groups cost at most \((1+n)^k\).
This and \(M\) are \(X^{o(1)}\) under the stated hypothesis
(split at \(k=\sqrt{\log X}\)). The remaining length and delay sums
cost a power of \(\log(2+X)\). This proves (4).

**Boundary.** For strong tournaments the ordinary groups can be taken
to be the strong components after deleting the edited endpoints. Thus
a strategy covering a positive fraction of all targets by these gains
must sometimes leave many vertices in nonsingleton components. An
apex-to-chain contact edit can do precisely that. The result imposes
no sparsity conclusion on the unrestricted single heights.

**Reproduction.** The [checker](../04-computation/experiments/chan_pak_free_two_apex_exact_successors.py)
tests the two-slot constants, every pair of single-site arms for all nine
masks, a full subset path count for mask 21 on those arms, all reflected
words through length three, signed even targets from -180 to 180 and the
first 18 Pollock corrections. It checks the short-arm obstruction through
\(n=6\). The general gain statements follow from (1)–(3). The counting argument for (4) is independent of these tests.

    python3 -B 04-computation/experiments/chan_pak_free_two_apex_exact_successors.py
