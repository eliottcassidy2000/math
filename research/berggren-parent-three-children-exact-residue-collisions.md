# When are the actual Berggren parent and three children four different residues?

The boundary quartet in the [harmonic parent/child chart](https://github.com/eliottcassidy2000/math/blob/eb3436188b979259fe9e2ee2cbddb83ccff310ae/research/berggren-harmonic-tetrahedron-first-split-at-five-and-platonic-duality.md) is not the actual quadruple of evolving values. For a Berggren parameter t=m/n the latter is
```
t,  A(t)=2−1/t,  B(t)=2+1/t,  C(t)=t+2.
```
On P¹(F_p), p odd, the number of parameters for which the actual quadruple is pairwise distinct is exactly
```
p−5−χ_p(−1)−χ_p(2).
```
Thus neither 3 nor 5 has a single injective actual parent-plus-children chart, even though the harmonic boundary has four distinct marks at each and the first axis split is at 5. The first prime for the actual quadruple is **7**, where exactly two parent parameters work. Among the five known Fermat primes the first one that works is **17**, with ten good parameters. This separates boundary directions, actual transport, and the parity stencil.

## The three ways the physical chart can fold

Both 0 and infinity fail because A=B there. For other parameters A and B are distinct, and C≠t. The remaining coincidences are exactly:
- t=±1 (B=C; at t=1 also A=t);
- t²=−1 (A=C), the same split half-turn appearing in the boundary calculation;
- (t−1)²=2 (B=t), the new second axis test.

The sets above, together with {0,∞}, are disjoint at every odd prime. In particular t²=−1 together with t²−2t−1=0 forces t=−1, which is impossible. Subtract their sizes from p+1. In the mod-8 order 1,3,5,7, the good counts are p−7,p−3,p−5,p−5. The ±1 and ±2 quadratic characters give an exact 1/8-wedge read here; reducing 3 and 5 to their common Boolean coefficients erases it.

## The actual tree samples every finite chart uniformly

Let M be any odd modulus and consider a uniformly chosen word of depth d in the three Berggren maps from t=2. The induced parameter distribution tends, as d→∞, to uniform on P¹(Z/M), defined factorwise over its prime powers. All maps are invertible and preserve this finite set, so their walk is doubly stochastic. It is irreducible already using A and C. Over each local factor write t=[u:v] primitive and call it finite if v is a unit. Translation C^k adds 2k without changing finite/infinite status. Choose k by CRT so every finite denominator-normalized t is moved away from 0 modulo its base prime. Then u is a unit in every local factor, whether the original point was finite or infinite, and applying A sends it to a completely finite point because the denominator of A([u:v]) is u. Completely finite points form one orbit under translations C^k. To reach a prescribed target t', choose k so that every finite component of C^(−k)t' avoids 2 modulo its base prime; all infinite components are automatically allowed. Then A^−1 C^(−k)t' is completely finite, since the denominator of A^−1([u:v]) is 2v−u up to sign. Translate to that preimage, apply A, then C^k. Take all chosen translations nonnegative by adding a period. The all-infinite point has a self-loop under C, so the finite irreducible chain is aperiodic and the limit is uniform.

In particular for distinct odd primes p_i the limiting fraction of level-d triples whose local parent/three-child charts are injective at **every** p_i is exactly the product of
```
[p_i−5−χ_(p_i)(−1)−χ_(p_i)(2)]/(p_i+1).
```
The same holds at prime-power precisions if injectivity is required already modulo their residue primes. This is an ensemble of all words at one depth, not a statement about an individual branch or new Fermat primes. It supplies a literal CRT prediction for the named tree, in addition to the harmonic boundary geometry.
