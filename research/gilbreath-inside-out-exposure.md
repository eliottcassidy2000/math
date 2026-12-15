# Using every coordinate in a Gilbreath failure bound

**PROVED for the stated input laws.** For \(n\) independent nonnegative
integer inputs \(X_1,\ldots,X_n\) bounded by \(D\ge2\), let \(F\) be
their apex under adjacent absolute differences. Define
\[
 \rho_i=\sup\{\Pr(X_i\in A): A\subset\mathbb Z
                      \text{ has no consecutive members}\}.
\]
Then
\[
 \boxed{\Pr(F>1)\le C(n,D)\prod_{i=1}^n\rho_i,\qquad
 C(n,D)=\sum_{j=0}^{D-2}\binom{n+2j-1}{2j}
               \le\binom{n+2D-4}{2D-4}.}                         \tag{1}
\]
This retains the full product in place of the square root in
[Chase–Hunter–Tao v1, Proposition 4.1](https://arxiv.org/html/2607.08712v1#S4).
It gives the exact exponential rate for uniform alphabets of size
\(D+1\) with \(D=o(n)\). A second form controls **few positive
payments even without a height bound**.

The input requirements matter. A deterministic sequence has point
masses with \(\rho_i=1\). There is no randomness hypothesis on actual
prime gaps elsewhere in this argument.

## 1. A nested list of divisibility tests

A bad apex \(F>1\) has a unique path following the strictly larger
parent back to a top site. In the forward direction the carried value
drops by the other parent's height at each step. Divide the path into
maximal pieces of constant height \(h_1>\dots>h_k\ge2\). Let \(I_j\)
be the top interval under the **last** cell of piece \(j\), so that
\[
 \varnothing=I_0\subsetneq I_1\subsetneq \cdots
              \subsetneq I_k=[1,n].
\]
The first cell of piece \(j\) lies at depth \(s=|I_{j-1}|\).
Every length-\((s+1)\) window in \(I_j\) has apex divisible by
\(h_j\). In fact these are the entries of row \(s\) feeding the last
cell of the piece. Starting with the first entry on the path, the
support of the carried cell in row \(s\) gains one endpoint per step.
If all previous entries are divisible by \(h_j\), the new endpoint
passes up to sign modulo \(h_j\) along the outside edge in the sibling
triangle. The zero sibling forces that endpoint divisible too. This is
the [zero-payment argument](gilbreath_prime_gcd_fences_and_late_tolls_20261214.md)
applied separately to every piece. Only divisibility is asserted.
A multiple may exceed the height being carried.

Now **fix the nested intervals and their labels**. Reveal the sites
of \(I_1\), then extend to each successive interval, one adjacent
endpoint at a time. Choose a deterministic order, such as the left
extensions first in each layer. There is no need to know the actual
order of the turns in the path. At the first addition after \(I_{j-1}\)
there are already \(s\) known sites, and at all later additions there
are at least that many. Inspect the new endpoint and its \(s\) nearest
known neighbors. This is one of the required windows. Its apex as a
function of the new input is a sequence of \(s\) maps
\(x\mapsto|x-c|\) with known integer centers. Each sends adjacent
integers to adjacent integers. Consequently the preimage of
\(h_j\mathbb Z\) contains no consecutive integers. The same observation
at \(s=0\) tests all the sites of \(I_1\).

At each exposure, conditional on the already revealed values, the
chance of passing is at most the corresponding \(\rho_i\). Iterated
conditioning yields the **whole** product for this fixed list. We
did not condition the inputs on the path being chosen. The list is
only used to define necessary tests. Union bounding over all lists
will handle the choice made by the actual triangle.

The simpler observation behind the same gain in the original
[tower formulation, Lemma 3.14](https://arxiv.org/html/2607.08712v1#S3.SS3)
is that a path through a fixed tower can be fixed before revealing
anything. In reverse order its supports expand one endpoint at a time,
and the corresponding path cells must take values in their prescribed
two-point sets. One can use both directions of expansion on this path.
The divisibility version here also records origin heights and the
number of actual decreases. These are different descriptions of the
obstruction.

## 2. Count the lists

Let \(N_{n,k}\) count the unlabeled strict interval chains above.
The innermost interval has any positive length, and each subsequent
layer adds \(\ell\ge1\) sites, split between the ends in \(\ell+1\)
ways. Those splits also determine the absolute position of the
innermost interval. Hence, with \(A=(1-z)^{-2}-1\),
\[
 N_{n,k}=[z^n]\frac{z}{1-z}A^{k-1}.
\]
For the labels choose \(k\) of \(2,\ldots,D\) in decreasing order.
Summing over all \(k\) gives
\[
 \sum_{k\ge1}\binom{D-1}k N_{n,k}
 =[z^n]\frac{z}{1-z}\frac{(1+A)^{D-1}-1}{A}
 =[z^n]\sum_{j=0}^{D-2}\frac{z}{(1-z)^{2j+1}}=C(n,D).
\]
Adding the missing odd lower indices in the binomial sum and applying
the hockey-stick identity gives the last bound in (1).
This counts candidate lists, including unrealizable ones.

## 3. Three consequences

**Uniform inputs and sharp rate.** If every input is uniform on
\(\{0,\dots,D\}\), then \(\rho=\lceil(D+1)/2\rceil/(D+1)\) by
pairing neighbors. With probability \(\rho^n\) all inputs are even.
Conditional on this event, after halving, each has odd probability
\(p\in[1/3,1/2]\). Modulo two the apex is the XOR over the nonempty
Pascal submask set of size \(m=2^{\operatorname{popcount}(n-1)}\).
It is odd with probability \((1-(1-2p)^m)/2\ge1/3\).
Thus
\[
    \tfrac13 \rho^n \le \Pr(F>1)\le C(n,D)\rho^n.
\]
Uniformly along \(2\le D=o(n)\), this gives
\(n^{-1}\log\Pr(F>1)=\log\rho+o(1)\). At cap two the upper bound
even has equality for the nonidentical laws uniform on
\(\{1,2\},\{0,1\},\ldots,\{0,1\}\). Only the row \(2,0,\ldots,0\)
fails, by [maximum rigidity](gilbreath_arbitrary_cap_maximum_runs_truncated_mergers_20261214.md).

**Paired alternatives.** For any fixed nonnegative integers \(u_i\)
and inputs \(u_i+\varepsilon_i\), \(\varepsilon_i\in\{0,1\}\),
at most \(C(n,D)\) bit choices give a bad apex if all choices are
bounded by \(D\). For each list there is at most one possible word,
recovered by the tests in §1. This is a deterministic assertion.
For example if \(D\le 0.145n\), the proportion among the \(2^n\)
choices is exponentially small, by
\((1+0.29)\log(1+0.29)-0.29\log(0.29)<\log 2\).
The positions of the pairs can differ, and the same proof uses the
smaller cap of the actual failing word when counting only those
failures under a prescribed cap.

**Paths with few decreases.** Drop the cap entirely and suppose
\(\rho_i\le r<1\) for all sites. For \(1\le K\le n\),
\[
 \Pr(F>1,\ \text{at most }K-1\text{ positive payments})
   \le\sum_{k=1}^K M_{n,k}\,2^{k-1}r^{n-k},                         \tag{2}
\]
where
\[
 M_{n,k}=[z^n]\frac{z}{(1-z)^2} A^{k-1}.
\]
For strictly positive inputs the factor \(z/(1-z)^2\) can be replaced
by \(z\). Indeed, for each interval chain now also choose the starting
site inside \(I_1\), which accounts for weighting its length \(\ell\)
by \(\ell\). For strictly positive inputs the first payment is immediate
if there is any step, so this interval is a singleton. Reveal the seed
first to learn \(h_1\). For each subsequent layer designate the side of
the first step into that layer, at cost at most two choices. Reveal its
new site first. This gives the actual \(h_j\) from known inputs. Reject
an invalid label and use its divisibility condition at every other
site in the layer. The \(k\) initial reads are free, proving (2).
One cannot just use the leftmost nonzero value as the label in place
of the seed on a general nonnegative input.

For \(K=o(n)\), the right side is at most \(r^n\exp(o(n))\).
Indeed \(M_{n,k}\le nN_{n,k}\) and \(\sum_{k\le K}N_{n,k}\le
C(n,K+1)\). This separates the *number* of decreases from their
sizes even for heavy-tailed laws.

## Scope and replay

The argument extends if each conditional input law, given the exact
values of the previously revealed contiguous interval on either side,
has the same separated-set upper bound for every possible history.
Independence is a sufficient way to ensure this property. Marginal
bounds alone do not suffice. For example take a common fair bit \(B\)
and inputs \(2+B,B,\ldots,B\) for \(n\ge2\). Each \(\rho_i=1/2\)
marginally, yet the apex is always 2. A test on prime gaps would have
to distinguish the actual lift of a word from all the other hypothetical
lifts in its pairs. Even a single exceptional word can matter at the
anchored wall.

Run the [checker](../04-computation/experiments/gilbreath_nested_intervals.py).

    python3 04-computation/experiments/gilbreath_nested_intervals.py
    python3 -O 04-computation/experiments/gilbreath_nested_intervals.py

**FINITE-EXACT.** On all 960,799 words of lengths 1 through 7 with
entries in \(\{0,\ldots,6\}\), each of 151,947 bad apices gives the
specified divisibility tests. In every case the interval list and
the quotients by two suffice to reconstruct the entire word even
when the decoder uses a different order from the greedy path.
No two bad words of the same length shared this data. A separate
interval-growth recurrence agrees with the formula for \(C(n,D)\)
in 460 cases, \(1\le n\le23,\ 2\le D\le21\). The
[odd-first-failure test](gilbreath-odd-failure-penultimate-payment.md)
uses the same witnesses for a different purpose on the actual
integer triangle.
