# Converse-fixed recursive necklace tournaments

Circular pass 062 (000020, manifest only; independent tournament duality, source methods excluded). Use the canonical carousel and strong-component grammar of nemenyi-crypto018-carousel-necklace-grammar.md. Write T(x) including empty, H=T-1, S=1-1/T, and A(x) for nonempty self-converse classes. Set Y=H(x^2).

**Theorem.** The exact ordinary self-converse series is
```
A(x) = [x(1-Y^2)+Y(1-Y)]/(1-2Y-Y^2).
```
The first twenty counts are 1, 1, 2, 2, 6, 7, 22, 25, 82, 94, 312, 358, 1198, 1375, 4626, 5312, 17934, 20607, 69734, 80158. The number of converse pairs at size n is (T_n-A_n)/2, and the quotient count is (T_n+A_n)/2. In particular at size five this subfamily has six self-converse classes and two distinct non-self-converse pairs.

Proof. Converse reverses an ordered strong-component list and replaces every component by its converse. For a carousel quotient it reverses the cyclic word and replaces each child by its converse. Let B be the strong self-converse series. On cyclic words of odd length a=2m+1, the number of rotation orbits fixed by twisted reversal equals the average of the fixed-word counts of the a twisted reflections. To see this, for each fixed orbit, each of its |orbit| words has exactly |stabilizer| choices of reflection fixing it, so the total is a; for each nonfixed orbit zero. Every reflection on an odd cycle has one fixed index and m pairs. Its fixed word has an arbitrary self-converse child at the fixed index and an arbitrary child on each pair, whose other member is forced to be the converse. Hence
B=x+A sum_{m>=1}Y^m=x+A Y/(1-Y).
The ordered strong-component list is a palindrome under converse: the first half arbitrary strong components paired at doubled weight, optionally one central self-converse strong component. Therefore 1+A=(1+B)/(1-S(x^2)). This yields A(1-S(x^2)-Y/(1-Y))=B-AY/(1-Y)+S(x^2)=x+S(x^2). Substituting S(x^2)=Y/(1+Y) gives the stated rational expression.

The formula has a clean parity separation: A_even=Y(1-Y)/(1-2Y-Y^2), A_odd=x(1-Y^2)/(1-2Y-Y^2). In particular dividing the odd part by x gives 1+ (2Y)/(1-2Y-Y^2), not the even series itself. Thus odd and even symmetry counts retain genuinely different weights even though both use the identical doubled-size grammar. Truncated integer convolution through degree 40 verifies integrality and the displayed census.

Archive roots: curvature-and-duality (fixed tetrahedron versus exchanged Platonic duals), across-fold seam (the central fixed site and its exchanged pairs are different marks), divisor-symmetry-unit-quotient (a fixed orbit needs the stabilizer multiplicity, not just pointwise fixed representatives). Riemann's equilibrium switching quotient similarly requires taking a canonical orbit before counting fixed boards, whereas here twisted reflection is applied to the canonical module word. This is a restricted converse atlas, not the full A000568 census or a proof of the size-five maximal ratio.
