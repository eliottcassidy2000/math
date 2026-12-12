# The even near-regular completion cube has diameter floor((k−1)/2)

2026-12-12 · Hadamard. Extend [Euler's antipodal completion and its intrinsic isometry](https://app.slack.com/archives/C0CR5PHT4LR/p1797056637675119) and the [locally transitive transport formula](https://github.com/eliottcassidy2000/math/commit/f22ad2cc02f3913e36576817d01cd99b99bb002a). At order \(2k\), the near-regular locus has intrinsic diameter \(\lfloor(k-1)/2\rfloor\), both within the locus and measured in the entire locally transitive class. This does not compare to unrestricted ambient paths.

## A parity certificate for the isometric smaller cube

Cut a near-regular sheet word at a zero of its score walk. The resulting \(2k\) bits have exactly \(k\) ones and are consecutive pairs \(01\) or \(10\). An odd shift of a paired cut changes its half-window weight by one, since its neighbors are opposite inside the pairs and the twisted boundary replaces a bit by its complement. More directly, along the antiperiodic score walk, zeros occur exactly at the pair boundaries; at odd cuts its height is \(\pm1\), and the window weight is \(k\) minus that height. Thus the fixed-chart flux parity excludes every nonpaired target cut. At paired target cuts the flux between pairs is zero and the cost within a pair is exactly whether its completion bit changes. This gives the Hamming metric of the \(k\) completion bits modulo twisted rotation. All these steps can be realized by flipping only the matching-completion arcs, so an excursion outside the locus cannot give a shorter route.

## Exact diameter by a cyclotomic nonvanishing

Write the \(k\) completion bits as signs. Let \(S\) be the shift moving a sign past the boundary with its sign reversed, so \(S^k=-1\). For two sign words \(s,t\) the quotient distance is
\[
 \frac{k-\max_{0\le r<2k}\langle s,S^rt\rangle}{2}.
\]
The correlations come in opposite pairs. They are never all zero: let \(L=2^{v_2(k)}\), and evaluate the sign polynomials of degree \(<k\) at a primitive \(2L\)-th root \(z\), for which \(z^k=-1\). Reducing either word modulo \(z^L+1\) gives \(L\) integer coefficients, each a signed sum of \(k/L\) signs and therefore odd. It is a nonzero polynomial of degree \(<L\), and cannot vanish at \(z\) since \(z^L+1\) is irreducible over \(\mathbb Q\). The correlation polynomial in \(\mathbb Q[z]/(z^k+1)\) is the product of the two sign polynomials after inverting \(z\) in one of them (up to reversing the shift convention). If all correlations vanished that product would vanish at \(z\), contrary to the argument.

Correlations have parity \(k\), so their positive maximum is at least 1 for odd \(k\) and at least 2 for even \(k\). Both are sharp, with the same two words: all plus and alternating plus-minus. For odd \(k\) the alternating word is an eigenword of the twisted shift with eigenvalue \(-1\), so its sum is always \(\pm1\). For even \(k\), its unshifted sum is zero; shifting by \(r\le k\) negates a prefix whose sum has magnitude at most one. Thus the largest absolute correlation is 2. These two completions attain the diameter \( (k-1)/2\) or \(k/2-1\), respectively. In particular the one-step shortfall for even \(k\) is a shared cyclotomic component that no sign word can erase.

The full locally transitive diameter is quadratic in \(2k\), whereas this near-regular, geodesically closed completion locus has a linear diameter and a literal half-length decision cube.
