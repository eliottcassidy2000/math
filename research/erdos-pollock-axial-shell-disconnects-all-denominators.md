# An all-denominator obstruction to axial Pollock rotations

**PROVED**, for fixed square shells and integer intermediate states. This strengthens [the finite rotation-bank obstruction](shannon-pollock-finite-pythagorean-bank-prime-lock.md) in a different direction. It also answers a question raised by [joint dyadic and ternary axial closure](riemann-pollock-axial-rotation-dyadic-and-ternary-closure.md): even when both local tests pass, and even if every rational axial rotation is allowed, integer connectivity can fail. A full three-coordinate rotation repairs the example in one step.

## Exact graph and witness

On the shell x²+y²+z²=N, let an edge be a rational rotation in one coordinate plane with integral endpoint. If two points agree in the untouched coordinate, the other two coordinates form vectors v,w of the same length. When their length is nonzero, the rotation has cosine (v·w)/(v·v) and sine det(v,w)/(v·v), both rational. The zero-length case needs only the identity. Thus on unordered absolute-value triples, connectivity is exactly that of the graph joining any two triples that share an absolute coordinate. Necessity holds for each individual edge. For sufficiency, signed permutations of determinant one can be made by integral quarter-turns. To make a specified common absolute coordinate agree, one can also change a second sign if needed. The remaining two coordinates can then be aligned by the single rational plane rotation. This quotient describes connectivity of whole signed-permutation orbits, not recovery of a designated labeling or a positive path within an orbit.

For N=62 there are only two sorted triples, (1,5,6) and (2,3,7). To check: the largest coordinate must be 5, 6, or 7. Their residual sums are 37 (no pair with coordinates ≤5), 26 (1²+5²), and 13 (2²+3²). They share no absolute coordinate. For every k≥0 the shell N=62·4^k is exactly the 2^k dilation: a sum of three squares equal to 0 mod 4 forces all three coordinates even. Consequently no integer axial chain joins X=t(1,5,6) to Y=t(−3,−7,2), t=2^k, even if signs, labels, and positivity of intermediate points are unrestricted and denominators are unbounded.

## Local access and an exact full move

At the primitive level both endpoints have the even coordinate in position 3 and exactly two units mod 3. These are the dyadic and ternary invariants in the cited joint closure result, so at k=0 the broad axial bank approximates the move at both primes simultaneously to any precision. Scaling transfers the approximation to every k.

There is an exact determinant-one rational orthogonal map, integral at 2 and 3, between the endpoints. In order, reflect in the planes normal to w=(−5,1,0) and n=(1,3,1), using r_v(z)=z−2(z·v)v/(v·v). The first plane fixes X since w·X=0. The second sends X to Y since n·X=22t and n·n=11. The composition has determinant one, with denominators dividing 13·11. It is not a chain of integer axial moves on that shell.

## What it changes in the two Pollock charts

The quartet offsets from the FCC map at X are t(6,−5,−1,0); at Y they are t(−4,1,−3,6). Each has sum zero and four distinct entries. At every center m≥5t+2 these are positive shifted indices for F(j)=(j³−j)/6, and also positive indices for O(j)=(2j³+j)/3. The square moment stays fixed. The signed coordinate product rises from 30t³ to 42t³, so the tetrahedral sum increases by 6t³ and the octahedral sum by 24t³. The tetrahedral and octahedral differences follow from the four-offset cubic identity, or direct expansion. The full rational move reaches new heights inaccessible by *any* integer axial route from that starting packet on the fixed shell.

This is a move-set separation, not an obstruction to Pollock representations with variable shells or centers. The discrete object worth retaining is the support graph on named retained coordinate values: local norm and parity registers do not encode its components.
