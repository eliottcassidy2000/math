# Negative quadratic conductors pin incidence components

This extends [the binary reciprocity graph law](https://github.com/eliottcassidy2000/math/commit/e1e6650334ba7fad32f0b6b74cf3d74ecdc7d729) for the fully glued binary coefficient model. Each inertia axis is a distinct odd conductor \(q_i\). Fix each \(q_i\equiv1\) or \(7\bmod 8\), write \(d_i=(-1)^{(q_i-1)/2}q_i\), and use \(K=\mathbf Q(\sqrt{d_1},\ldots,\sqrt{d_n})\). Call \(i\) negative if \(d_i<0\). Every \(d_i\equiv1\bmod8\), so \(2\) splits and infinity has at most a cyclic image.

For each pair with at least one positive vertex, draw an undirected edge when both directed local bits are \(1\). For each pair of negative vertices, exactly one directed local bit is \(1\); orient its edge from the vertex whose local row contains the pair. The latter edges form a tournament on the negative vertices. Call a vertex **pinned** if it emits one of those arrows. Let \(G\) be only the undirected graph, and let \(f(G)\) count components of \(G\) containing no pinned vertex. The exact unpadded localization kernel dimension is
\[
                              \binom n2-n+f(G).
\]
For padding by \(E/H\), take the set \(U_H\) of indices whose local bivector is nonzero and whose two-plane lies in \(H\). The rank detected inside \(\bigwedge^2 H\) is \(|U_H|\) minus the number of unpinned components wholly contained in \(U_H\). No coordinate hypothesis on \(H\) is needed.

## 1. Row proof

At \(q_i\) the local bivector is \(e_i\wedge w_i\), where the \(j\)-th coordinate of \(w_i\) is the nonsquare indicator of \((d_j/q_i)\) for \(j\ne i\). For two negative vertices these two indicators are complementary by quadratic reciprocity. Replacing unsigned \(q_j\) by \(d_j\) flips both signs for each such pair and preserves complementarity. For other pairs the signs are equal.

For a proposed relation with row coefficients \(z_i\), an undirected edge \(ij\) imposes \(z_i+z_j=0\); an arrow \(i\to j\) imposes \(z_i=0\). Hence a relation is a constant on each undirected component, with the constant forced to zero if that component contains a pinned vertex. This proves the rank formula. Under padding, only rows whose planes are contained in \(H\) survive, by the exterior restriction formula. Relations among them extend by zero on omitted rows, so the same pinned-component argument proves the padded formula. All primes outside the marked set are unramified, and neither the real place nor the split place at \(2\) contributes a bivector.

## 2. Distribution: a single tournament sink controls the correction

In the iterated prime limit in the fixed classes mod 8 (last cutoff tends to infinity first), each new pair bit is independent and fair by CRT and Dirichlet, as in the graph case. With \(h\ge1\) negative vertices, the negative tournament either has no sink or one sink, where a sink has no outgoing edge. For \(h\ge2\) its probability of having a sink is \(h/2^{h-1}\), since the prescribed directions for distinct sink candidates are mutually exclusive. The formula also holds at \(h=1\).

Here is the full conditional law of \(f(G)\), given the tournament and the graph induced on the positive vertices. For each component of the positive graph let \(s\) be its size and \(a_s=2^{-hs}\), the probability it has no edge to any negative vertex.
* With no sink, every negative vertex is pinned, and the probability-generating function of \(f\) is \(\prod_s(1-a_s+a_s z)\).
* With a sink, set \(b_s=(1-2^{-s})(1-2^{-(h-1)s})\), the probability that a component links both the sink and some pinned vertex. Then the generating function is
\[
         \prod_s(1-a_s+a_s z)
            +(z-1)\prod_s(1-a_s-b_s+a_s z).
\]
For this second formula, the positive components with no links to negative vertices always supply a free component each. The sink supplies one more free component precisely when no positive component connects it to a pinned vertex. The cross-edge variables for different positive components are independent, giving the second product. At \(h=0\) one just recovers the ordinary component law.

If all \(n\ge2\) vertices are negative, the kernel is \(\binom n2-n+1\) with relative density \(n/2^{n-1}\), and \(\binom n2-n\) otherwise (the latter case has zero probability at \(n=2\)). At \(n=3\) the cyclic orientations therefore give a zero kernel with relative density \(1/4\), something impossible with just one positive conductor on each of the three axes.

An explicit all-negative example is \(\mathbf Q(\sqrt{-7},\sqrt{-23},\sqrt{-31})\). Euler's criterion gives \((23/7)=(31/23)=(7/31)=1\), with reverse signs all \(-1\). After the sign twists the three local nonzero bivectors are the three different coordinate edges, so there is no localization kernel. This uses three noncyclic primes, rather than the six needed to realize the same three coordinate planes with primes \(1\bmod8\).

These are finite coefficient laws, not a computation of an actual Habiro repair square or a comparison of geometric charts.
