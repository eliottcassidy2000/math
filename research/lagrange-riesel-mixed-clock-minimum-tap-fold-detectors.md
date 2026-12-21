# Minimum-tap detectors of a mixed clock's cyclotomic gluing

The [mixed-clock atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/b325dff4a235bd19ed76d03f4de61ded2914c31d/abstract-concepts/riesel-mixed-clock-cyclotomic-gluing-and-periodic-wall.md) compares the intact cyclic shift to the direct sum of integral cyclotomic sectors reduced separately. It gives a power of t^m−1 that vanishes on the latter but survives on the former. Retain that reduction and ask a spatially sharper question: how many actual tap positions must *any* translation-invariant linear detector read?

Work over F_p and write d=mp^a, a≥1, p∤m, and L=d/p. A tap mask is the canonical degree<d representative of a polynomial modulo t^d−1. Its number of taps is the number of nonzero coefficients. Require that the same polynomial act by zero on the split clock, and not by zero on the regular intact clock R. A basis-free readout can then tell them apart for suitable input, though not for every input.

## The entire detector space is a repetition code

The split minimal polynomial is (t^m−1)^(p^a−p^(a−1)): at every root the maximum Jordan length is φ(p^a), as in the atlas argument. This polynomial equals
```
E(t) = (t^d−1)/(t^L−1) = 1+t^L+...+t^((p−1)L).
```
Therefore every detector is exactly E(t)g(t) for a unique nonzero g of degree <L. The p summands have disjoint supports in their canonical blocks, so **the exact tap count is p times the tap count of g**. The minimum is **p taps** and all minimizers are a nonzero scalar times a translate of the evenly spaced mask E. If instead one measures the shortest contiguous circular window containing all taps, the minimum is (p−1)L+1 positions: any nonempty support contains one full p-point orbit of spacing L, whose largest vacant gap is L−1. The evenly spaced mask attains the bound. This is an exact lower bound, not a search restricted to difference polynomials.

## The output is the folded tape, repeated

For x in R let x̄ be its reduction modulo t^L−1, so each folded coordinate is the sum of the p input entries in the corresponding lane. Since E(t)(t^L−1)=t^d−1,
```
E(t)g(t)x(t) = E(t) [g(t)x̄(t) mod (t^L−1)]  in R.
```
The multiplication rank is exactly L−deg gcd(g,t^L−1), because multiplication by E embeds the small ring into R and folding onto the small ring is surjective. In particular every minimum-tap detector reaches the maximum possible rank L (twice L on the two regular homology summands). It recovers the p-lane fold up to scalar and shift. Its kernel consists exactly of inputs whose lane sums vanish, so it has p^(d−L) blind inputs. Gate cancellations and cyclotomic gluing are not the same as information about the actual primality of entries.

At d=15, modulo 3 the unique minimum pattern up to translation is taps 0,5,10 with rank 5 per regular copy. Modulo 5 it is taps 0,3,6,9,12 with rank 3. For binary cyclic tapes the detector is just the XOR of antipodes; increasing the period can preserve two taps while forcing them farther apart. The [literal Lucas lookup](https://github.com/eliottcassidy2000/math/blob/a25e2a413841964002236024294b8a73b1d3434a/research/lagrange-gilbreath-lucas-literal-adaptive-lookup.md) is a different reading model: it asks about presence of a window pattern, rather than a specified linear XOR of points. The periodic parity proof does not transfer to an integer Gilbreath cone with a real boundary or establish a Riesel covering.

## Higher precision: each new digit forces another equal fold

Now ask for a mask with coefficients modulo p^s which annihilates the integral split clock *at precision p^s*, but which is nonzero modulo p (called primitive here). At each stage separate the cyclotomic factors of orders ep^a for e|m. Over Z/p^s these factors are pairwise comaximal across e, since already modulo p they have disjoint roots. A mask annihilates those split sectors iff each factor divides it (apply multiplication to 1 in the quotient), equivalently iff their product divides it. Their product is the same integer E(t)=1+t^L+...+t^((p−1)L). The mask is uniquely E(t)g(t) in canonical degrees, now over Z/p^s. On every lower sector, t^L=1, so E acts as p. Thus g must annihilate the lower split clock at precision p^(s−1), with no other condition. The base case s=0 imposes no constraints, and at a=0 the split factors are pairwise comaximal even before the first step, so no nonzero mask exists at any positive precision.

It follows that for 1≤s≤a the reductions modulo p of all masks are precisely the p^s identical blocks of length d/p^s. Every one of these reductions is attained by taking the exact p^s-fold integer repetition; all checks terminate after s stages. In particular a primitive detector requires at least p^s nonzero physical taps and has reduced rank at most d/p^s, with equality in both bounds for the equally spaced p^s-point sum. For s>a there is no primitive detector at all. At d=45, p=3, exact killing modulo 9 requires at least nine taps and the corresponding fold has rank five on reduction modulo three. That stronger requirement is on the same split lattice at greater precision; it is not a better ordinary mod-three readout. On a binary period-2^a clock, precision modulo 4 similarly replaces two antipodal entries by four quarter-positions, while the underlying ordinary binary Rule 90 trace does not contain the required mod-4 guarantees.
