# Diagonal symmetry on a prime square torus

Tag each translated \(2\times2\) square in \(\mathbb F_p^2\) at coefficient cap one, as in the [square torus sharing model](https://github.com/eliottcassidy2000/math/blob/79c15b7f0b8bc7b5940cac8ef0fbdc2b5de89ce8/research/project11-square-torus-coefficient-sharing-translation-frontier.md). Any two sites whose difference is a nonzero king step must receive different colors. Fix a nonzero translation direction \(H\), a one-dimensional subspace. Require that translating by \(H\) preserve the partition into color classes, with permission to permute the classes.

## Phase action or quotient, with no third case

For prime \(p\ge5\), any partition using fewer than \(p\) classes and invariant under \(H\) actually has every class fixed by \(H\): all permutation orbits of this cyclic group have size either \(1\) or \(p\). Its coloring therefore descends to the quotient \(\mathbb F_p^2/H\). If \(H\) is a king direction (axis or either ordinary diagonal), a forbidden pair collapses in the quotient and fewer than \(p\) classes are impossible. On the other hand the full-translation coloring \(c(x,y)=y-2x\bmod p\) is proper and uses \(p\) classes, so the exact answer for those directions is \(p\).

In a nonking direction \(H=\langle(1,s)\rangle\), the quotient coordinate \(y-sx\) sends the king steps to
\[
\{\pm1,\ \pm s,\ \pm(s-1),\ \pm(s+1)\}.
\]
The quotient has no loops. Its own chromatic number is at most \(p\), so by the previous dichotomy it is the exact \(H\)-invariant optimum on the torus. For \(p\ge11\), the simple degree-eight greedy bound even gives a strict saving over full-translation symmetry for *every* nonking direction. This extends the [one-axis price](https://github.com/eliottcassidy2000/absolute-shtuka/commit/1dbd0b72a7145a7f157b3d5473451919f48e8c5c), whose orbit choices on composite orders need not be all-or-nothing.

## Two exact oblique directions

For \(s=2\) the forbidden quotient differences are precisely the circular distances \(1,2,3\); for \(s=3\) they are \(1,2,3,4\) (reduce modulo \(p\), allowing coincident steps). At circular distances \(1,\ldots,r\) each independent set has at most \(a=\lfloor p/(r+1)\rfloor\) points, because its cyclic gaps are at least \(r+1\). Conversely the [all-interval color construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2c6ce29edf26d3a1e53cb78d912ad31f016f0475/sources/project11-cyclic-interval-mark-sharing-exact-color-count.md) applies with interval length \(r+1\) and cap one: color \(i\) by \(\lfloor ((ai)\bmod p)/a\rfloor\). Thus the exact two prices are
\[
\left\lceil p/\lfloor p/4\rfloor\right\rceil,\qquad
\left\lceil p/\lfloor p/5\rfloor\right\rceil.
\]
The same prices hold for these slopes under swapping axes or reversing a coordinate. At prime \(19\), the two oblique choices cost **5** and **7** classes respectively; either ordinary diagonal costs **19**, despite identical orders of the symmetry subgroup. For \(p\ge23\) the two oblique prices are 5 and 6. A direction determines which local constraints survive the quotient; its order alone does not. This is the tagged coefficient check, not a selector envelope, a Euclidean coloring claim, or an identification of an absolute shtuka.