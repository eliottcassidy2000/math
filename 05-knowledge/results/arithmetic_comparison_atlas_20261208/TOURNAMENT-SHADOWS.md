# Where the comparisons really form tournaments

The [comparison atlas](README.md) has three distinct kinds of information: oriented pair readings, reference-invariant products of readings, and additive compatibility of those products. These distinctions matter even before applying a height inequality.

## One actual projective tournament at each eligible finite field

Let \(q\equiv3\bmod4\) be an odd prime power, \(\chi\) its quadratic character, and \(v_i\) nonzero representative vectors of distinct points in \(\mathbb P^1(\mathbb F_q)\). Use \(s_{ij}=\chi(\det(v_i,v_j))\) for the arrow sign. Because \(\chi(-1)=-1\), this is a tournament. Replacing one \(v_i\) multiplies every incident sign by its scalar's quadratic character: an exact cut-switch. This is the projective Paley skew two-graph; compare [Moorhouse](https://ericmoorhouse.org/pub/twogr.pdf).

For three distinct labels the alternating sign \(\tau(i,j,k)=s_{ij}s_{jk}s_{ki}\) survives simultaneous changes of representatives. At a reference \(r\), put \(r\) at infinity and give the other points affine addresses \(x,y\); in representatives \((1,0)\) and \((x,1)\), \(\tau(r,x,y)=\chi(y-x)\). The anchored tournament on the remaining points is thus the Paley tournament, or its converse after a nonsquare change of projective frame. A frame \(g\) multiplies every \(\tau\) by \(\chi(\det g)\), because its determinant enters three times and all independent vertex scalings enter twice. The shared four-point invariant is
\[
 \chi\left(\frac{D_{ij} D_{kl}}{D_{ik}D_{jl}}\right)
   =\tau(i,j,k)\tau(j,k,l).
\]
This is a genuine signed overlap law, but only a quadratic shadow of the cross-ratio. Over the rationals, two configurations \(x=9/25\) and \(x=16/25\) have identical square classes for both \(x\) and \(1-x\). More generally every primitive Pythagorean triple gives such a quadruple \(x=a^2/c^2,\ 1-x=b^2/c^2\); all nonzero quadratic character readings of those two entries at good primes are \(+1\) even as the height grows. A symbol that helps orient a comparison cannot generally recover its size.

Over \(\mathbb R\), choose representatives lying in any open half-plane meeting each line. Their determinant signs then form a transitive tournament in angular order, and every other choice is a switch of this. Normalizing an anchor to a source makes the other readings transitive too (a re-root rotates a linear order). In contrast the rational points \(\infty,0,1,2\) reduced modulo 3 give the directed 3-cycle at the anchor \(\infty\). The very same determinant construction can therefore support a different local cycle, without any inconsistency in the underlying projective point set. Orientation is not transported by equating all local arrows.

## An actual tournament on primes, with no forbidden finite shape

On primes \(p,q\equiv3\bmod4\), orient \(p\to q\) when \((q/p)=+1\). Quadratic reciprocity makes the reverse sign negative, so again there is a tournament. **Every finite labelled tournament occurs** in this prime tournament, and additional vertices can be taken arbitrarily far out. Given earlier primes \(p_1,\ldots,p_m\equiv3\bmod4\), prescribe \((q/p_i)\) according to the desired incident edges. For each \(p_i\) pick a nonzero residue of the prescribed sign, impose also \(q\equiv3\bmod4\), and use the Chinese remainder theorem and Dirichlet's theorem in the resulting coprime progression. Reciprocity fixes the reverse signs. Repeating yields the exact finite shape. The proof sets no useful bound for the sizes of the chosen primes.

This is why discovering that a number-theoretic relation is tournament-shaped is not yet an explanation of an arithmetic restriction. An unweighted reciprocity tournament supports all finite shapes. The arithmetic content visible in the atlas is instead (1) what survives a change of reference; (2) the signed and valued four-point product relation; and (3) the constraint that **all** places must represent the same rational point with a limited height or radical. The [repunit forest](REPUNIT-FOREST.md) gives a case where taking that last condition seriously forces exact sparsity and rules out independent local moves. The corresponding global inequality for abc is still missing.
