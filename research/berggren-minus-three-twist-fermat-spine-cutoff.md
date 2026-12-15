# The locally soluble −3 orientation twist stops at the first Fermat parent

The [orientation-twist classification](https://github.com/eliottcassidy2000/math/blob/8eeaae71cee5b47ecb2c1dbf6cd0d39685ba22dc/research/berggren-orientation-local-twist-classification-mod40.md) gives a genuinely rationally soluble example at d=−3. It improves the ternary split density from 1/8 to 3/8 across the full tree. On the fixed Fermat spine the same twist does precisely the opposite of what a naive reading of that density suggests: it never splits after the first rung.

Set Q(t)=3t⁴−16t³+30t²−32t+27 and t_j=2^(2^j), so the marked Fermat index is t_j+1. The twisted orientation asks Y²=D Q(t_j) for d=−D. At j=0, t=2 gives Q=3, so D=3 works. Modulo 7, the orbit alternates 2,4: 2²≡4 and 4²≡2. This blocks −3 only on odd rungs. The all-later-rung proof is instead at 19: the six-cycle below has Q everywhere a nonzero square, whereas 3 is a nonsquare. This is a single fixed obstruction at the marked later slopes, not an obstruction to a curve point at 19.

## Two fixed prime fences, and one moving fence

At 19 the orbit after t=2 is the 6-cycle (4,16,9,5,6,17). The Q values on it are (9,4,4,17,17,7), all nonzero squares mod 19. Thus every squarefree D supporting any rung j≥1 must be a nonzero square modulo 19. At 7 it must instead match the rung: a nonzero square on odd rungs and a nonsquare on even rungs because Q(4)≡4 and Q(2)≡3. Divisibility by either prime does not help: it gives odd valuation. These conditions are in addition to the all-completions mod-40 conditions. This is a modular-multiplication-table test: 7 reads the phase bit, whereas 19 traverses six addresses but preserves the square color. For example D=123 passes both at the odd rung j=1 and actually hits t=4.

For every odd prime p≠3 dividing an earlier Fermat number t_m+1 with m<j, squaring gives t_j=1 mod p. Therefore Q(t_j)=12 mod p and (D/p) must equal (3/p), with p∤D. This holds even if that earlier Fermat number is composite. It is a necessary test, not a criterion for Fermat primality or a sufficient global point test.

## All integral parents of the −3 twist

The affine integer abscissae with a rational point are exactly −1,0,1,2,3. For integer t a rational square root of 3Q(t) is integral. Put A=3t²−8t+4. Then
```
3Q(t)−A²       = 2t²−32t+65
(A+1)²−3Q(t)   = 4t²+16t−56.
```
Both are strictly positive with A≥0 for t≤−7 or t≥14, so the target lies between consecutive squares. Checking −6 through 13 leaves precisely (t,|Y|)=(−1,18),(0,9),(1,6),(2,3),(3,6). For a separate rational-slope bound, write t=m/n in lowest terms, n>0. A point supplies an integer Z with Z²=3Q(m,n), where Q is homogenized. With K=9m²−24mn+13n², one has (3Z)²−K²=80 n³(7n−3m). For |m|≥24n³ this is nonzero and strictly between −(2K−1) and 2K+1: K≥8m², and the absolute difference is at most (240+560/24)|m|n³<11m². So every such finite rational slope satisfies |m|<24n³. This is a height fence by denominator, not a finiteness claim for rational points.

The [actual Fermat chart](https://github.com/eliottcassidy2000/math/blob/e0236d32d9b4a9067b0e0355857d8ee9ed4731b2/research/berggren-farey-four-port-fermat-spine-platonic-curvature.md) and the [face-XOR versus global return distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/face-xor-and-petersen-pentagon-books.md) are the two relevant atlas routes: the fixed dynamics and the missing return both have to be retained. No inference from density on all tree words to the named orbit is needed.
