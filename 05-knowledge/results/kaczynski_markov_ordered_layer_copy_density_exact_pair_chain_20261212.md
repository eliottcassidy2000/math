# Proper copy density for positively Markov tournament layers

2026-12-12. [Hadamard's iid ordered-layer theorem](hadamard_iid_ordered_tournament_layer_copy_density_20261212.md)
extends to stationary finite-state Markov layers with a strictly positive
transition matrix \(P\). The rate comes from a **finite pair chain**;
replacing it by the iid upward masses is generally wrong. The key
same-word issue is handled by a logarithmic block transfer, not by
pretending the next source letter is conditionally fresh.

Take a finite reflexive compatibility relation, and let \(U(a)\)
be the set of legal target types for source type \(a\).
For a fresh \(P\)-walk from \(b\), let \(K_a(b,b')\) be the distribution
of the state at its first strictly positive hit of \(U(a)\), and
\(m_a(b)\) the mean hitting time. These are finite linear systems
or absorbing-chain resolvents. On admissible pairs \((a,b)\),
\(b\in U(a)\), use the transition
\[
 (a,b)\longrightarrow(a',b')
   \quad\text{with probability }P_{aa'}K_{a'}(b,b').
\]
It is strictly positive on its finite state space: the direct
one-step hit of any legal \(b'\) already has positive probability.
Write \(\sigma\) for its stationary law and set
\[
 \Gamma=\sum_{(a,b)}\sigma(a,b)\sum_{a'}P_{aa'}m_{a'}(b).
\]
Almost surely the best upper density of a proper increasing
self-copy of the single Markov word is \(1/\Gamma\), and a
proper copy realizes it as a limit. The same holds for actual
strong tournament layers whose sizes lie in \([m,2m)\).

## 1. Independent-word comparison rate

In two independent \(P\)-words, after a hit with current source
\(a\) and current target \(b\), the next source is \(a'\) with law
\(P(a,\cdot)\). By the target strong Markov property, the next hit
has the hitting kernel above. Thus the mean advance per source
letter is \(\Gamma\). Uniformly in the finitely many initial states,
the cumulative advance on \(L\) source letters is within
\(\epsilon L\) of \(\Gamma L\) except on probability \(C_\epsilon
e^{-c_\epsilon L}\). In detail, replace the target hitting kernel
by its exponentially weighted hitting kernel in the displayed pair
matrix. All waiting times have uniform geometric tails since
every step has a positive chance to hit each nonempty set \(U(a)\).
The matrix is analytic near zero, its log Perron root has derivative
\(\Gamma\) at zero by the stationary left and constant right vectors,
and its positive Perron eigenvector bounds all matrix-power row sums
by a constant times the Perron power. Apply Chernoff with fixed
sufficiently small parameters of either sign. The first match
from any prescribed source or target initial state only changes
the uniform constant.

## 2. The same word transfers once there is a gap

As in the iid proof, drill the first omission at a prescribed
index and then take the earliest compatible match for each source.
The landing indices \(J_i\) dominate the source indices by at least
one thereafter, and \(J_{i-1}\) are stopping times for the single
word. Conditional on the explored word through \(J_{i-1}\), the
future target is a \(P\)-walk from its current state. This gives
uniform geometric upper tails for each next advance, even though
the source is already known. The conditional exponential moment
bound and Borel--Cantelli imply \(J_i\le C i\) eventually
almost surely, for a deterministic \(C\) (depending on \(P\)).

If some type has a proper legal set, the lag actually grows linearly.
The event that the first target attempted for that type fails has
conditional probability at least \(\min_{a,b}P_{ab}>0\).
A bounded martingale difference law applied to these first-attempt
indicators, and the ergodic frequency of restrictive source types,
give \(J_i-i\ge c i\) eventually almost surely for some \(c>0\).
If there are no restrictive types the lag remains fixed and the
result is immediate with \(\Gamma=1\).

For a fixed deterministic source start \(i\) and deterministic
target start \(j\ge i+L\), look at the source block of the next
\(L\) letters from \(i\), and start the greedy target search just
after \(j\). The joint law of that block and the \(P\)-tail starting
at \(j\) is bounded by \(1/\pi_{\min}\) times the corresponding
independent-word law. Indeed the two segments are disjoint, and,
conditional on \(X_j\), the future is fresh; the conditional mass
of \(X_j\) given the source block is at most one, whereas its
stationary mass is at least \(\pi_{\min}>0\). Consequently the
independent advance concentration holds with this one extra factor
for every such deterministic pair.

Now take \(L=\lceil C_\epsilon\log(i+2)\rceil\) and union bound over
all these target starts \(j\) up to \(Ci\). For \(C_\epsilon\) large
the bounds are summable in \(i\). Thus eventually **every** disjoint
block/target-start comparison in that range is typical, including
the random greedy one: the linear lag guarantees disjointness.
Partition the greedy comparison into these consecutive source
blocks. Their advances sum to \((\Gamma+O(\epsilon))\) times
the matched length; each block has length \(O_\epsilon(\log i)\),
so monotonicity fills the gaps between endpoints. Let \(\epsilon\)
decrease through a countable sequence. This proves \(J_i/i\to\Gamma\)
on the one original Markov word, without any independence
assumption on its pre-exposed demands.

The greedy indices are smallest among copies with the same
first omission. Taking the intersection of the almost-sure
statements over its possible indices gives the upper bound
for every proper copy. For actual tournament layers, a strong
source layer fits inside one target strong component and the
size window prevents two sharing it. Stationary ergodic mean size
multiplies source and target layer counts by the same constant;
partial endpoint layers cost \(O(1)\) vertices. Thus physical
vertex density is also \(1/\Gamma\).

## 3. A two-type diagnostic

For a symmetric two-state chain with stay probability \(p\),
an antichain of types has \(\Gamma=1+2p\). Indeed on a repeated type
the target first-return mean is 2, and on a changed type its
hitting mean is \(1/(1-p)\). For the chain \(0\le1\) instead,
given source type 0 the stationary target type is 1 with
probability \(2p/(1+2p)\), by the three-state pair equations;
given source type 1 the target is 1. Inserting these probabilities
gives
\[
           \Gamma=\frac{1+4p}{1+2p},
      \qquad d_*=\frac{1+2p}{1+4p}.
\]
Thus identical one-letter frequencies can give different copy
densities. At \(p=1/2\) both formulas recover the iid values.

## 4. A quantitative same-word error

[Hadamard's independent Markov argument](https://github.com/eliottcassidy2000/math/commit/2c03e43206e310da1ccf1db8827c92a7376bd82e)
also gives the pair-chain limit. The block method makes it
quantitative:
\[
                  J_n=\Gamma n+O_{\rm a.s.}(\sqrt{n\log n})
\]
from each fixed first omission.

In the independent calculation the same analytic Perron bound gives
a deviation \(t\) on a block of length \(L\) with probability at most
\(C\exp[-c\min(t^2/L,t)]\), by optimizing the Chernoff parameter
inside one fixed small neighborhood of zero. For each deterministic
start \(i\), simultaneously test all target starts \(j\le Ci\)
and all block lengths \(1\le L\le c_0 i\) for which \(j\ge i+L\);
there are \(O(i^2)\) choices. The joint-law comparison is still a
fixed factor. With \(t=A\sqrt{i\log(i+2)}\) and \(A\) sufficiently
large, the failure probabilities are summable. Choose \(c_0>0\)
smaller than the almost-sure linear lag bound. Match whole source
blocks of length \(\lfloor c_0 i\rfloor\) from each greedy start
\(i\), and use the simultaneous bound also for the final partial
block. The successive starts grow geometrically, so the sum of
the square-root errors is \(O(\sqrt{n\log n})\).
This proves an almost-sure rate for the genuinely same-word
comparison, not a central limit assertion about the two heads.
