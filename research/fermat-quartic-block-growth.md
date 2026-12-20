# Growing block bounds for every extra start and gap at 1 and 27

**PROVED.** Write \(n\ge3,\ k=2^n,\ P=F_n\), and fix
\(0<\epsilon<1\). A block means \(c2^t\bmod P\) with arbitrary
\(t\in\mathbb Z\) and \(0<|c|\le 2^{k^{1-\epsilon}}\).
Let \(b(h)\) be the fewest such blocks summing to \(h\).
For the actual [joint word](fermat-adjacent-marks.md) the following
bounds hold uniformly as \(n\) grows. Put \(L=n/\log(2n)\).
All implied constants can depend on \(\epsilon\).

| \(h\) | Lower bound on \(b(h)\) |
|---|---|
| Either member of an adjacent pair | \(\gg L^2\) by [zero products](fermat-zero-product-compression.md) |
| Every start except 1 at either site | \(\gg L^{13/12}\) |
| Every distance above one within either site | \(\gg L^{29/28}\) |
| Every distance above one in the combined word | \(\gg L^{53/52}\) |

The first row needs both sides of a zero product. The remaining
rows use a single polynomial and its leading term. This also
strengthens the asymptotic [Nim block law](fermat-nim-blocks.md),
which supplies better explicit small-index constants.

## A polynomial version of the lifting argument

Let \(G\) be a fixed integer polynomial of degree \(d\ge2\), with
all its roots in \(\mathbb Q(\sqrt3)\) and all its rational roots
integral. Suppose \(G(h)=0\bmod P\) but \(h\) is not congruent to
any integer root. Then
\[
      b(h)\gg_{G,\epsilon}
       L^{(4d-3)/(4d-4)} .                                     \tag{1}
\]
The [gap polynomials](fermat-adjacent-marks.md#large-gaps-in-the-raw-word)
of degrees 8 and 14 meet the conditions for distances above one,
since distance two does not occur. For starts use
\(X^2(X^2-s)\), \(s=1,27\). The half interval removes the negative
integer roots. For a same-site gap in the combined estimate we
can use the stronger degree-eight result.

Choose a shortest word of length \(w=b(h)\), so no nonempty
partial word vanishes. We may assume \(w\le n^2\).
Expand \(G\) at the word and record all signed binary carries
as in the [zero-product lift](fermat-zero-product-compression.md#carry-records-and-a-lift-retaining-reduction).
There are initially at most
\[
      T=\sum_{j=0}^d |G_j| \left(\sum |c_i|\right)^j
\]
terms, where \(G_j\) is the coefficient of \(X^j\). Thus
\(H_0=1+\lfloor\log_2 T\rfloor\) satisfies
\(\log_2 H_0\le(1-\epsilon)n+O_{G}(\log(2n))\).
A record has position row of absolute sum at most \(2d\),
coefficient of \(k\) of magnitude at most \(d+1\) when \(k>H_0\),
and constant term of magnitude at most \(H_0\).

As in that proof, write each original position as an active
variable plus an offset or as an offset alone. Offsets are
integer affine expressions in permanent variables and \(k\).
At each stage lift all records with zero active part simultaneously
using (4) there. We account for the size condition below.
Suppose there are \(m\) active variables. **Every \(d\)-element
set \(S\) of them has a comparison** against a different multiset
of at most \(d\) active variables. Indeed if the terms of type
\(S\) cancelled internally the common lift, after stripping their
active powers, would give
\[
                        d! G_d\prod_{i\in S} x_i=0 ,
\]
where \(x_i\) is the lifted sum of offset terms in block \(i\).
Only the leading term of \(G\) can use all \(d\) variables.
All \(x_i\) are nonzero by reduction back to the nonzero partial
word with its common power removed. This contradicts the field
identity in characteristic zero.

Fix one comparison for each \(S\) and cancel the shared active
variables on its two sides. We now have relations with active parts
\[
                \sum_{i\in E(S)} z_i-\sum_{j\in Q(S)} z_j ,
       \qquad \emptyset\ne E(S)\subseteq S,\quad
       E(S)\cap Q(S)=\emptyset,\quad |Q(S)|\le |E(S)| .          \tag{2}
\]
Here \(Q\) can have repetitions. These relations need not keep
every index of \(S\). Treating all \(d\) as surviving would lose
the main difficulty.

## A sampling lemma for unequal target multiplicities

Fix \(d\). For all sufficiently large \(m\) a promotion of
\(O_d(m^{1-\delta})\) variables, with
\[
           \delta=\frac1{4d-3},\qquad
           \alpha=(2d-2)\delta,\qquad 2\alpha=1-\delta,
\]
covers \(\gg_d m\) vertices. Covered means promoted or incident
to a relation with active part one variable or a difference of
two distinct variables, up to sign. Only the records (2) are needed.

**Removing shared frequent targets.** Draw \(S\) uniformly from
the \(d\)-sets. For each \(i\) form
\[
    L_i=\{v:\Pr(v\in Q(S)\mid i\in S)> m^{-\alpha}\}.
\]
Each list has size at most \(d m^\alpha\). Put on a permanent
list \(H\) any vertex occurring in more than
\(\eta m^{1-\alpha}\) lists, where \(\eta=1/(8d^3)\).
There are at most \((d/\eta)m^{2\alpha}\) such vertices.
With probability at least \(1/2\), the lists \(L_i\setminus H\)
for \(i\in S\) are pairwise disjoint. Indeed, writing \(r_v\)
for the number of lists containing \(v\), the probability of any
intersection is bounded by
\[
    \binom d2\frac{\sum_{v\notin H}r_v(r_v-1)}{m(m-1)}
    \le \binom d2 \frac{\eta m^{1-\alpha}\,d m^{1+\alpha}}{m(m-1)}.
\]
In this good event some \(i\in E(S)\) has at most **one occurrence**
in \(Q(S)\) belonging to \(L_i\setminus H\). Otherwise disjointness
would force at least \(2|E(S)|\) target occurrences.
Assign this set \(S\) to one such \(i\). If
\(p_i=\Pr(S\text{ assigned to }i\mid i\in S)\), then
\(\sum_i p_i\ge m/(2d)\), so at least \(m/(4d)\) vertices have
\(p_i\ge1/(4d)\).

**Finding disjoint trials at one such vertex.** After promoting
\(H\), a sufficient further promotion for a set assigned to \(i\)
consists of the remaining source partners and all target labels
except at most one occurrence. If a frequent target in
\(L_i\setminus H\) occurs, leave that occurrence. Otherwise leave
one target when all remaining targets are distinct and nonempty.
If a target repeats we can instead take all its distinct labels
and still use at most \(d-1\) target labels. This gives a trial
set of size at most \(2d-2\) avoiding \(i\). If all its members
are promoted, \(i\) is covered. The one target left out, if any,
has coefficient one. This handles doubled and higher coefficients
without ever dividing a variable by an integer.

For fixed \(i\), conditional just on \(i\in S\), the probability
that \(S\) is assigned to \(i\) and a given vertex is needed in
its trial is at most
\[
                    (d-1)/(m-1)+m^{-\alpha}
                          \le 2m^{-\alpha}.
\]
The first term bounds source partners. Every target used in the
trial is outside \(L_i\). An empty trial already covers \(i\).
Otherwise greedily take disjoint trials, each time deleting sets
whose trials intersect the one taken. Each deletion costs at most
\(2(2d-2)m^{-\alpha}\) conditional probability, out of mass at
least \(1/(4d)\). Hence there are \(\gg_d m^\alpha\) disjoint trials.

**One common sample.** Independently promote each vertex with
probability \(C_d m^{-\delta}\) for a sufficiently large fixed
constant and large \(m\). For each such \(i\), the trials have
independent success events, each of probability at least
\(C_d^{2d-2}m^{-\alpha}\). Thus its probability of coverage is at
least \(3/4\). This estimate is individual. No independence across
different \(i\)'s is used. Expected sample size is \(C_d m^{1-\delta}\).
Discarding samples of more than four times this size loses at most
one quarter of the possible coverage on the selected vertices.
An outcome covers at least half of them. Including \(H\) gives
the asserted budget.

## Completing the argument

Contract stars and root edges as in the
[zero-product proof](fermat-zero-product-compression.md#termination-and-the-determinant-bound).
We remove a fixed positive proportion of active vertices each
round, counting promotions. Every leaf substitution uses just one
relation (2), with total offset norm \(O_d(H+1)\) if current
offsets have norm at most \(H\), scaling the constant by \(1/H_0\).
Thus \(O_d(\log(2w))\) rounds give polynomially bounded norms.
The total number of promotions is \(O_d(w^{1-\delta})\), including
promotion of the bounded final remainder. All original carry
records are retained for the lift, even though only selected
records are used in the substitutions.

If any lift fails its sufficient size condition, (4) and the
determinant bound in the zero-product proof give
\[
          n\le\log_2 H_0+O_d(w^{1-\delta}\log(2w)).
\]
This implies (1). If every lift succeeds, the last one gives a
root of \(G\) in the field generated by a dyadic root of unity
and an odd radical of 2. This field
[omits \(\sqrt3\)](fermat-nim-blocks.md#preserve-the-simultaneous-phases).
The lifted word must therefore equal an integer root, contradicting
reduction modulo \(P\). This proves the claim.

## Rule 90 at more than linearly many blocks

Take the usual polynomial of marked starts, on the ordinary line.
Let \(A\ge0\) have its binary support covered by \(o(L^{53/52})\)
intervals of length at most \(\lfloor k^{1-\epsilon}\rfloor\),
and let \(0\le u\le 2^{\lfloor k^{1-\epsilon}\rfloor}\).
For all sufficiently large widths in such a family, the output
weight at time \(t=A+u\) is exactly
\[
  W(t)=(N_1+N_{27}-2C)\,2^{\operatorname{popcount}(t)}
             + C\,2^{\operatorname{popcount}(t+1)},\qquad
  C=2^{\omega(P)-1}-1 .
\]
Indeed any overlap between different groups would give a starting
distance above one as a difference of binary submasks of \(A\)
plus a shift of magnitude at most \(u\). Assigning each bit to
one interval gives one signed block per interval for the
difference and at most one more for the shift, contradicting
the last row of the table. Then apply the
[Pascal group count](fermat-nim-blocks.md#exact-pascal-weights-beyond-isolated-powers).
For a single site the exponent improves to \(29/28\).

**OPEN.** These exclusions persist on the entire family where
a lone initial mark gives \(W(t)=2^{\operatorname{popcount}(t)}\).
They still permit that word. For the requested uniform failure
one would need a positive lower bound on the *number* of pairs.

## FINITE-EXACT controls

Run `python3 -B 04-computation/experiments/fermat_quartic_block_growth.py`.
On every start except 1 at the two sites on \(F_5,F_6\), the
checker expands the quartic on signed nonadjacent digits and finds
a crossing for every four-element source set. Separately, for
\(2\le d\le4,\ 1\le r\le d\) it exhausts all ordered target words
of lengths zero through \(r\) on \(d\) labels. Every label is
assigned to one of the \(r\) disjoint lists, to no list, or to
the promoted set. All 506,921 cases admit the required trial at an
assigned source. These check the repeated-label issue and the first
round of the carry argument. The growth estimate uses the proof.

SHA-256 of checker and standard output, respectively

    cdb26fb177f45eb6e1d25fd0f2af4337f95b5661461980f2e7a210d7d0353c0a
    4a990dccad5e207316ca673e9f65cf3931b45630bd2088e20750b159af384e1a
