# Smooth lengths give perfect codes in the q-sheet tournament chart

2026-12-12. [Euler's exact interval classification and ternary code](https://app.slack.com/archives/C0CR5PHT4LR/p1797041003960819)
extend to every possibly composite alphabet \(q\ge3\). For the cyclic
\(q\)-sheet chart of width \(m\), a compatible family has size at
most \(q^{m-1}/m\). This bound is attained **if and only if every
prime factor of \(m\) divides \(q\)**. If \(q\) has at least two
distinct prime factors, even at widths not satisfying that
divisibility, its capacity is
\[
                    (1+o(1))\,q^{m-1}/m,\qquad m\to\infty .
\]
This is the capacity of the physical switch chart, not the unrestricted
cycle-order compatibility number.

## 1. The physical comparison and its zero-sum boundary

The chart has \(q\) rows and \(m\) columns placed in row order.
A word \(s\in(\mathbb Z/q)^m\) cyclically shifts the rows of column \(i\)
by \(s_i\). Relative words are differences under column relabelling.
A clash means that two adjacent nonempty blocks exchange order and
both remain intervals. The exact nonzero forbidden words are the
nonzero constants and the words \(a\mathbf1+1_I\), where \(I\) is a
nonempty proper cyclic interval; using \(-1_I\) is equivalent to
adjusting the baseline and taking the complement.

For completeness, compare the two exchanged blocks of lengths \(a,b\).
If either length is at least \(m\) but at most \((q-1)m\), that block
suffices to read every column shift. A length not divisible by \(m\)
determines its start residue from its unequal column-count pattern,
so its shift is constant. For length \(\ell m\), each column carries a
proper interval of \(\ell\) rows, and its starting row is the base
row plus the indicator for being before the starting column.
Comparing two such windows gives exactly a baseline plus an interval
step. A block longer than \((q-1)m\) would have the other block shorter
than \(m\). Both lengths are then nonmultiples, and comparison of
start residues under the exchange forces their sum to be a multiple
of \(m\), hence \(qm\). The full window cannot move at all; a short
block would then move by the nonmultiple length of the long block,
contrary to preservation of its column counts. If both blocks are
shorter than \(m\), the two start-residue conditions force \(a+b=m\);
the union window reads every shift as above.

Conversely, take a prescribed proper cyclic interval \(I\) as the
columns of the first block in a length-\(m\) window, and its complementary
arc as the second. Start the target window at the first column of
the complementary arc, so the blocks exchange places. The required
row displacement of the first block is exactly one more than that
of the second. For each fixed starting column, the base rows of a
length-\(m\) window include \(0,\ldots,q-2\). Their differences range
over all residues mod \(q\) for \(q\ge3\), so every constant baseline
for the two displacements occurs. A nonzero constant exchanges
whole rows by rotating the full window. Direct block-interval enumeration
matched this classification on every relative word for
\((q,m)=(3,6),(4,5),(5,4),(6,4)\), with \(92,83,64,77\) forbidden
words respectively.

Now take cyclic differences \(d_i=s_i-s_{i-1}\), with indices
modulo \(m\). Their range is exactly
\(V=\{d\in(\mathbb Z/q)^m:\sum d_i=0\}\), and the fibers are the
constant cosets. A compatible family takes at most one lift per
fiber. Between different fibers compatibility is independent of
the chosen lifts, and a clash in \(V\) is addition of one root
\(e_i-e_j\) with \(i\ne j\). This reduces capacity exactly to an
independence problem on \(V\), with no linearity restriction on codes.

## 2. Sharp arithmetic capacity

The \(m\) words \(e_i-e_0\), including zero, are pairwise
conflicting. Average over their translates in \(V\); each
translate contains at most one member of a compatible family.
Since \(|V|=q^{m-1}\), this gives the bound \(q^{m-1}/m\).

Let \(H\) be any finite abelian group annihilated by \(q\), of size
at least \(m\). Assign the \(m\) boundary positions distinct addresses
\(b_i\in H\), and use the syndrome
\[
                      d\longmapsto \sum_i d_i b_i .
\]
It is well defined modulo \(q\); no root \(e_i-e_j\) has zero syndrome.
Thus the kernel is a compatible family of size at least
\(q^{m-1}/|H|\). If every prime divisor of \(m\) divides \(q\), take
\(H=\prod_{p\mid m}(\mathbb Z/p)^{v_p(m)}\) of size exactly \(m\).
Using all its addresses makes the syndrome onto, since
\(b_i-b_0\) runs through \(H\). This meets the upper bound.
Conversely meeting it implies \(m\) divides \(q^{m-1}\), impossible
if \(m\) contains any prime outside \(q\). This proves exact
perfectness at all smooth widths, including mixed prime widths
such as \(q=6,m=12\), not just powers of the alphabet.

Finally, if two distinct primes \(p_1,p_2\) divide \(q\), the smallest
integer of the form \(p_1^u p_2^v\) above \(m\) is \((1+o(1))m\).
For any fixed \(\eta>0\), the first sufficiently many nonnegative
multiples of the irrational \(\log p_1/\log p_2\) form a finite
\(\eta\)-net modulo one. After \(m\) is large, choose one of
those exponents \(u\), then \(v\ge0\), to land within \(\eta\)
on the upper side of \(\log m/\log p_2\). The overshoot in the
original scale is at most a factor \(p_2^\eta\); let \(\eta\)
decrease. Using addresses in
\((\mathbb Z/p_1)^u\times(\mathbb Z/p_2)^v\) proves the asymptotic
capacity. For a prime-power alphabet one still obtains the
constant-factor all-width lower bound by taking the next power
of its underlying prime.

## 3. Correcting several intervals at small characteristic

[Euler's rational-function decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1797041104146809)
uses \(2t\) power sums at prime \(q>2t\).
The direct multiplicative syndrome extends through small
characteristics as long as one **prime-power factor** of the
sheet alphabet exceeds \(2t\). Let \(p^s\mid q\) with
\(p^s>2t\), take \(m=p^a\), and put \(K=\mathbb F_m\).
Use the abelian group
\[
            H_t=1+XK[X]/(X^{2t+1})
\]
under multiplication. Its size is \(m^{2t}\), and it is
annihilated by \(p^s\) in multiplicative notation, since
\((1+f)^{p^s}=1+f^{p^s}=1\) in the quotient. Assign the
boundary position with label \(x\in K\) the unit \(1-xX\).
The syndrome of \(d\in V\) is \(\prod_{x\in K}(1-xX)^{d_x}\),
well defined for exponents modulo \(q\).

A sum of at most \(t\) oriented interval errors gives a quotient
of two products of at most \(t\) linear factors. If two such
quotients agree modulo \(X^{2t+1}\), cross multiplication gives
a polynomial of degree at most \(2t\) divisible by \(X^{2t+1}\),
so it is zero. Unique factorization identifies the canceled
integer endpoint multiplicities at all nonzero labels. The
zero label is recovered by signed balance. This corrects the
derivative error, not a nonunique interval decomposition;
the unobservable global sheet rotation is still quotiented out.

The kernel gives at least \(q^{m-1}/m^{2t}\) compatible
correcting words. The error ball has
\(m^{2t}/(t!)^2+O_t(m^{2t-1})\) elements, because its
leading configurations have two disjoint \(t\)-subsets of
positive and negative endpoints. The inequality \(q>2t\)
prevents aliasing of their signed integer counts.
The packing density is therefore at least \(1/(t!)^2+o(1)\).
No division by \(1,\ldots,2t\) is needed in the decoder.

In particular, for **every** \(q\ge3\) there is a subsequence of
widths with asymptotically perfect single-interval correction:
an odd prime divisor works by the parabola case, and if \(4\mid q\)
one may use widths \(m=2^a\). In the latter case the two
coefficients of the truncated unit are the two additive
length-two Witt coordinates after a change of coordinates.
An elementary model is \(K^2\) with
\((x,y)+(u,v)=(x+u,y+v+xu)\) in characteristic two; its exponent
is four and the address \([x]=(x,0)\) satisfies
\([x]-[y]=(x+y,(x+y)y)\). The first coordinate identifies
the unordered displacement and the second recovers the
orientation, precisely what a single characteristic-two
field syndrome would miss.
