# The compatibility graph of cycle orders has an exact degree series

2026-12-12. The [three-arc rule](kaczynski_erdos40_optimal_cycle_tile_three_arc_compatibility_20261212.md)
and the [all-size compatible-family construction](shannon_cycle_tile_ternary_blockers_all_size_inflation_20261212.md)
suggest distinguishing the full neighborhood of one order from the much
smaller universally compatible families. Cut each order after the fixed
closing edge, retaining \(n\) positive gap labels. Let \(d_n\) count
orders compatible with the identity, **including the identity itself**.
Relabelling gives the same local count at every order. Then
\[
 D(z)=\sum_{n\ge1}d_n z^n
       =\left(P^{\langle-1\rangle}(z)+\frac{z^2}{1+z}\right)^{\langle-1\rangle},
 \qquad P(z)=\sum_{n\ge1}n!z^n ,
\]
where inverses are formal compositional inverses. Moreover
\[
                  \frac{d_n}{n!}
       =e^{-1}\left(1-\frac3n\right)+O(n^{-2}).
\]
This concerns the degree of the compatibility graph, not its clique number.

## 1. The all-order formula

A forbidden encounter with the identity is exactly a contiguous position
interval whose values are consecutive, and which splits into one
contiguous higher block followed by one contiguous lower block.
Thus the order avoids every common interval that is skew decomposable.

In the canonical substitution decomposition of a permutation
([Albert, Atkinson and Klazar](https://arxiv.org/abs/math/0304213)),
this is equivalent to having **no skew node**, as follows.
A skew node itself supplies the forbidden interval. Conversely, suppose
all children of a decomposition node already avoid forbidden intervals.
At a sum node, an interval crossing a child boundary is a direct sum of
two nonempty parts, hence cannot be a skew sum as well. At a simple
quotient node of length at least four, the children met by a common
interval must form a positional and value interval in the quotient.
If this meets two children it therefore meets all children. A proper
common interval meeting them all would have to omit extreme values
from an end-position child; the first and last position of a simple
quotient are neither its minimum nor its maximum, so that is impossible.
The whole inflated simple node cannot split as a skew sum: a split
between children would be a skew split of the quotient, and a split
through one child would force one of the adjacent child boundaries
to be a skew split of the quotient too. This proves the equivalence.

Put \(S(u)=\sum_{\ell\ge4}s_\ell u^\ell\) for the simple permutations.
The sum-indecomposable part of the no-skew class has series \(z+S(D)\);
a general order in the class is a nonempty sequence of these parts.
Thus \(D/(1+D)=z+S(D)\). In the unrestricted class the sum and skew
decomposable parts each have series \(P^2/(1+P)\), so
\(P=z+2P^2/(1+P)+S(P)\). Eliminate \(S\) to obtain
\(z=P^{\langle-1\rangle}(D)+D^2/(1+D)\), as claimed.

Direct enumeration through \(n=9\) agrees with formal inversion:
\[
 1,1,1,3,19,131,1003,8669,83421 .
\]
The next three formal counts are \(882429,10170829,126873199\).
Thus at eight gaps there are 8,668 compatible neighbors excluding
the identity.

## 2. The first asymptotic correction

Let \(E_j\) be the event that \(j+1,j\) appear as that adjacent
decreasing pair in a uniform random permutation. Any \(k\)
specified events can be merged into chains, giving probability
\((n-k)!/n!\). Inclusion-exclusion gives exactly
\[
 \Pr(\text{no }E_j)
 =\sum_{k=0}^{n-1}\frac{(-1)^k}{k!}(1-k/n)
 =e^{-1}(1+1/n)+O(n^{-2}).
\]
The remaining forbidden intervals contribute two corrections of
size \(2e^{-1}/n\) each.

* Length three: with all \(E_j\) absent, only the orders 312 and
  231 on a consecutive value triple can obstruct. Each specified
  triple order has probability \((n-2)!/n!\) by contracting its
  contiguous block. Conditional on it, all but \(O(1)\) of the
  decreasing-pair tests form the ordinary tests for a uniform
  permutation of the \(n-2\) contracted symbols. The missing or
  boundary tests each have probability \(O(1/n)\); hence the
  conditional probability of no \(E_j\) is \(e^{-1}+O(1/n)\).
  Intersections contribute only \(O(n^{-2})\): disjoint value
  triples are two contracted blocks and cost \(O(n^{-4})\) for
  each of \(O(n^2)\) pairs; overlapping distinct triples must
  form one contiguous block of four or five values and cost
  \(O(n^{-3})\) per pair, with \(O(n)\) pairs. Thus this
  correction is \(2e^{-1}/n+O(n^{-2})\).
* Whole permutation: a split at length 1 or \(n-1\) means first
  entry \(n\) or last entry 1. Each event has probability \(1/n\)
  and conditional no-\(E\) probability \(e^{-1}+O(1/n)\).
  Their intersection and all intersections with the length-three
  correction total \(O(n^{-2})\). For a triple not meeting the
  forced endpoint one contracts in the remaining \(n-1\) symbols;
  for a triple meeting it the other two entries are forced.
  Whole-permutation cuts with both sides at least two have
  total probability bounded by \(\sum_{a=2}^{n-2}\binom n a^{-1}
  =O(n^{-2})\).

For length \(4\le\ell\le n-1\) the union bound over its consecutive
value interval and its splitting point is at most
\[
 \frac{(n-\ell+1)(n-\ell+1)!}{n!}
     \sum_{a=1}^{\ell-1}a!(\ell-a)!
 \ \ll\ \frac{n-\ell+1}{\binom n{\ell-1}} .
\]
Indeed the factorial sum is \(O((\ell-1)!)\), by separating the
two endpoint terms and using \(\binom\ell a\ge\binom\ell2\) in
the remaining terms. The last display sums to \(O(n^{-2})\):
separate \(\ell=4\) and \(\ell=n-1\), and for the others separate
the near-end binomial index \(n-3\) from the range
\(4\le\ell-1\le n-4\). Therefore no other interval changes the
coefficient of \(1/n\). Subtracting the two corrections from
\(e^{-1}(1+1/n)\) proves \(e^{-1}(1-3/n)+O(n^{-2})\).

The local density staying near \(e^{-1}\) is consistent with
[Euler's exponentially small clique-density upper bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797040702323119):
neighborhood size and simultaneous pairwise compatibility are
different observables.
