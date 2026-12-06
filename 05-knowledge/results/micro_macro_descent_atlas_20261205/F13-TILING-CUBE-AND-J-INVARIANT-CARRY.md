# The F13 marked tiling cube and the precision of its j-readout

Companion to [the four-vertex boundary atlas](FOUR-VERTEX-BOUNDARY-QUATERNION-ATLAS.md) and [the 12–13–23 prime/puzzle comparison](EXPONENTIATION-TRIANGLE-AND-PUNCTURE-PRIMES.md). This is a second model: the F7 bracket-character construction does not become an alternating character construction over F13.

## Eight states with their marked relabelings retained

Use coherent boundary orientations on the tetrahedron's four faces. Multiply the three arrow signs around each face. Cut switching leaves those products invariant; their total product is +1, because every edge is traversed in opposite directions on its two faces. At marked vertex 0, choose the cut-switch gauge making it a source. The other three face signs then read the three remaining edges, and the last sign is determined. Encode a negative sign as a bit. The three bits form a cube. Even relabeling permutes coherently oriented faces; odd relabeling additionally complements every sign. For the marked \(S_3\), this gives a two-point orbit on the constant bits and a free six-point orbit on the remaining bits. The two constant states are the two directed triangles in the source gauge.

On \(\mathbb P^1(\mathbb F_{13})\) remove \(0,1,\infty\) and the harmonic triple \(2,7,12\). The two equianharmonic roots of \(t^2-t+1\) are \(4,10\). The other six settings form a free orbit. A checked dictionary is:

| Face bits | Phase |
|---|---:|
| 000 | 4 |
| 100 | 3 |
| 010 | 6 |
| 001 | 5 |
| 011 | 9 |
| 101 | 8 |
| 110 | 11 |
| 111 | 10 |

The generators \(\rho(t)=1/(1-t)\) and \(\iota(t)=1/t\) act as \((123)\) and \((23)\) on the coherently signed faces. For example the \(\rho\)-cycles are \((3,6,5)\) and \((9,8,11)\), and \(\iota\) interchanges 4 and 10 and pairs the other phases as \((3,9),(6,11),(5,8)\). The table transports all 12 cube edges, but a phase alone does not carry an unmarked \(S_4\) action: the Klein kernel moving some face states is invisible to scalar cross ratio. Among prime fields \(p\ge5\), exactly 13 gives all eight settings after the specified deletions (the count is \(p-5\)). More generally the surviving phase set contains a marked cube iff \(p\equiv1\bmod3\) and \(p\ge13\), since the cube requires both the order-three fixed pair and a free orbit.

At depth \(r\) in \(\mathbb Z/13^r\) preserve the six excluded residues. There is exactly one two-orbit and \((8\cdot13^{r-1}-2)/6\) free orbits by Hensel lifting and the absence of a transposition's fixed residue among survivors. Every cube requires the same Hensel-lifted pair, so a disjoint cube splitting is impossible for \(r>1\). More precisely, \(13^{r-1}\) free orbits reduce bijectively to the base hexagon; each yields exactly one equivariant section of the displayed cube (the poles must be the Hensel ones). The other free orbits are born over the two base poles. For each exact pole distance valuation \(s=1,\ldots,r-1\), these contribute \(4\cdot13^{r-s-1}\) free orbits. This follows by counting \(12\cdot13^{r-s-1}\) points on each annulus and dividing the paired total by six. Mod 169 this gives 13 honest lifts of the old hexagon, four newborn hexagons, and the one pair (147,23).

## Exact precision lost in the unordered readout

The Legendre [j-invariant](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=67)
\[
j(t)=256\frac{(t^2-t+1)^3}{t^2(1-t)^2}
\]
is unchanged by the anharmonic transformations, so it has forgotten the phase marking. Let \(\alpha,\beta\) be the two equianharmonic Hensel roots at any \(p\equiv1\bmod3,\ p\ge7\). Use \(w=(t-\alpha)/(t-\beta)\) near \(\alpha\). In this coordinate \(\rho\) is multiplication by a primitive cube root \(\omega\); the three punctures have \(w^3=c\) for a unit \(c\). The zeros of the displayed rational function are the two poles of the cube state, each of order three, and the poles of the function are the three punctures of order two. Thus as a rational function of \(w\) it is \(C w^3/(w^3-c)^2\), with \(C\) a unit. Equivalently the rational function of \(W=w^3\) has unit linear coefficient at 0 and is an isometry on \(p\mathbb Z_p\); the difference quotient of \(W/(W-c)^2\) is \((c^2-WW')/((W-c)^2(W'-c)^2)\), a unit.

In particular \(v_p(j(t))=3v_p(t-\alpha)\). If two distinct phase orbits have \(v_p(w)=v_p(w')=s\ge1\), then
\[
v_p\!\big(j(t)-j(t')\big)=2s+\max_{i=0,1,2}v_p(w-\omega^i w').
\]
Indeed the three factors of \(w^3-w'^3\) each have valuation at least \(s\), and at most one has more, since the cube roots are distinct mod \(p\). This quantifies the information that is lost even after identifying the three rotations. At 13 and mod 169, all five orbits represented over the base pole pair (the pair itself and four new hexagons) have the same scalar \(j=0\bmod169\). The first surviving scalar digit is at precision \(13^4\); it separates the four newborn hexagons by the nonzero cube classes of the leading displacement and separates them from the original pole pair. Thus a finite observer reading only \(j\bmod169\) cannot see the split at the first lift.

## Same Q8 lift, opposite halving

For either equianharmonic root \(t\) over \(p\equiv1\bmod3\), the nonidentity double transpositions of the four marks lift to determinant-one matrices, just as in the F7 calculation. Indeed \(t(1-t)=1\), and \(\chi(t)=\chi(1-t)=\chi(-1)\) because \(t\) has order six. Their determinants, up to squares, are \(-t,\ t-1,\ t(1-t)\), all squares. The lifts of the distinct involutions have square \(-I\), hence anticommute and generate \(Q_8\). But in the Legendre curve the root differences are all squares exactly when \(p\equiv1\bmod12\). Then each 2-torsion point can be halved, all of \(E[4]\) is rational, and for \(p\equiv7\bmod12\) no nonzero 2-torsion point can be halved. At 13 both curves have exactly 16 points by the Hasse bound and their subgroup of size 16; over 7 direct counts at 3 and 5 give 4 and 12. The same projective lift governs both behaviors, with the character of \(-1\) the extra test. In the prior atlas the phrase 'no rational point of order four' was restricted to \(p\equiv3\bmod4\), not to every field supporting a quaternion lift.
