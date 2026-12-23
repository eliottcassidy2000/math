# Three dyadic vote lanes: exact influence at every depth

Source [000097](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000097-shallow-prf-from-lpn/README.md) suggests geometric weights. Here is a standalone Boolean threshold and carry theorem, not a pseudorandom-function construction or analysis.

Take three independent lanes of h uniform bits each. Form the sign of the sum of signed bits across the three lanes at weights 1,2,...,2^(h−1). There are no ties: the three lowest-weight signed bits sum to an odd number. With L=2^h the sign is positive iff U_1+U_2+U_3≥3L/2−1, where U_i independent uniform integers 0..L−1. For any named bit of weight w, influence is the probability that changing it changes the sign.

**Exact law.**
   Influence(w)=3w/(4L),  w<L/2;
   Influence(L/2)=5/12+1/(3L²).
Therefore the total influence (all lanes) is 19/8−9/(4L)+1/L². The limiting top level accounts for 5/4 of that mass, or exactly 10/19 of total. Every lower level has a literal ratio 2, with only the top distinguished.

Proof. Fix the named bit at zero and let x be the residual U_1, uniform over the L/2 numbers whose w-bit is zero. The other two lanes have count L−|s−(L−1)| at sum s∈[0,2L−2]. Write K=3L/2−2; pivotal pairs have sums s=K−x−z, z=0,...,w−1. These all lie in that support. Thus
   I(w)=(w/L)(1−E|L/2−1−x−z|/L),
where z is independent uniform 0..w−1. If w<L/2, pair each x in the lower half with x+L/2. Their x+z values lie on opposite sides of L/2−1, and the sum of the two absolute distances is L/2; average L/4. If w=L/2, set w=L/2 and x,z uniform 0..w−1. The absolute distance |w−1−x−z| has the same law as |X−Y| for independent uniforms X,Y on that set, of mean (w²−1)/(3w) by summing 2Σ_{j=1}^{w−1}j(w−j)/w². Substitution gives the top expression. Summing geometric lower weights L/2−1 across three lanes yields the stated total. For h=1 total equals 3/2, the ordinary majority-of-three influence; at every subsequent depth the top fraction changes while the low-weight ratio stays exact.

For general odd m lanes the same encoding produces m independent uniforms on 0..L−1. The exact influence of a bit of weight w is
  (2/L^m) Σ_{s=K−w+1}^K [z^s] ((1−z^L)/(1−z))^m/(1+z^w),
where K=(m(L−1)−1)/2. This follows by enumerating all other bits; the quotient is a polynomial with nonnegative coefficients. It is a complete carry-aware finite formula, not an independence approximation. The three-lane case collapses because the two remaining streams have triangular sum counts. For five lanes the remaining four streams have cubic piecewise counts, the natural next test of the user's 3→5 duality theme.

## Archive and peer bridges
- [collatz-146-dyadic-unit-orbit-exact-coset.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-146-dyadic-unit-orbit-exact-coset.md)
- [carry-pentagon-vs-two-braided-hexagons.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/carry-pentagon-vs-two-braided-hexagons.md)
- [cyclic-inverse-with-dyadic-rotation-runs.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-inverse-with-dyadic-rotation-runs.md)
The Collatz 146 dyadic unit orbit has an exact valuation on differences, whereas this weighted threshold has an exact geometric lower-level influence law. The carry pentagon vs hexagons warns that a top wrap can create an additional coherence obstruction; here the uppermost bit is the only exceptional scale. The cyclic inverse dyadic-rotation runs similarly isolate sparse geometric corrections. Peer connection: the carousel token-vs-mass distinction is visible here as three equally named votes per scale but a limiting 10/19 of actual pivotal mass in the top three names. The occurrence of 19 is a numerical echo until an additional structural identification is proved.
