# A standard 61-sphere built from the five ranks, the 56-site shelf and the 39 chess readings

Let $D=(2,3,6,18,36)$. On a real $8\times8$ board take the common kernel of every row sum, column sum and sum on each diagonal of either slope. Complexify that space to $K$. Give $K$ the quadratic form $Q(g)=\sum_{i,j}g_{ij}^2$ from the physical board cells. The exponent pair $19,37$ consists of the index-two simplex values of the top two ranks; it also gives the shortest directed and reflection-symmetric cellular 19-clocks. [Arithmetic and clock minima](../nim39_fraction_dynamics_20261210/SHORTEST-19.md) · [Four-family chess tomography](../nim39_fraction_dynamics_20261210/CHESS-CLOCK-GHOSTS.md)

**PROVED using classical Brieskorn–Pham and Kervaire–Milnor results; signature FINITE-EXACT.** The link at zero of
$$
  \sum_{d\in D}x_d^d+u^{19}+v^{37}+Q(g)=0,\qquad g\in K ,
$$
is diffeomorphic to the **standard $61$-sphere**. Before adding the hidden chess directions, the link of the first seven summands is an **exotic homotopy 11-sphere of order 248** under connected sum. After only the first new exponent 19, its middle homology in degree four is $(\mathbb Z/19)^{162}$. Before either extension the original seven-dimensional link has $H_3=\mathbb Z^{162}\oplus(\mathbb Z/2)^8$. Thus one can see precisely where the original homology obstruction disappears and where a smooth obstruction survives. [Original integral link computation](HOMOLOGY.md) · [Brieskorn sphere classification and invariants](https://math.unm.edu/~cboyer/papers/sasEsphbig.pdf#page=8)

**The board count has its native meaning in both characteristics.** Encode a board by a polynomial of bidegree at most $(7,7)$. All four families of line sums vanish exactly when the polynomial is divisible by $(X-1)(Y-1)(X-Y)(XY-1)$. Each factor follows by substitution into the individual line sums; the four distinct irreducibles are coprime in the unique-factorization sense. The remaining polynomial has bidegree at most $(4,4)$, giving 25 coordinates and scan rank 39 over the reals, complexes or binary field. The quadratic form is positive definite on the real kernel, so its complexification is nondegenerate. Hence $Q$ contributes precisely 25 quadratic suspensions up to complex linear coordinates. The total ambient dimension is $5+2+25=32$, giving link dimension $2\cdot32-3=61$. The link type now requires the homology and smooth calculation below.

### What one coprime axis does to a whole integral lattice

**PROVED.** Let $M$ be a finite free abelian lattice with finite-order monodromy $h$, $h^m=1$, and $I_a$ the augmentation lattice of the $a$-cycle, $a\ge2$. For $\gcd(a,m)=1$, the map coming from the old fixed lattice gives a natural isomorphism
$$
 (M\otimes I_a)_{h\otimes\mathrm{rotation}}
 \simeq M/(1+h+\cdots+h^{a-1})M
 \simeq M^h/aM^h .
$$
The new fixed lattice is zero. Indeed the first identification evaluates the rotation indeterminate at $h^{-1}$; multiplying the resulting operator by a unit gives $S_a(h)=1+\cdots+h^{a-1}$. For each nontrivial eigenvalue $\lambda$ the value is $(1-\lambda^a)/(1-\lambda)$. Raising to $a$ permutes the nontrivial eigenvalues with their multiplicities by rational Galois invariance. Hence $|\det S_a(h)|=a^{\operatorname{rank}M^h}$. The inclusion of $M^h$ induces an injection modulo $a$: if $S_a(h)v$ is fixed, $S_a(h)(h-1)v=0$ and the determinant is nonzero, so $v$ was fixed. The orders on both sides agree. The tensor has no invariant rational eigenmode since a nonidentity $a$th root cannot cancel an $m$th root. The product of **two** new exponents prime to $m$ and to each other consequently gives zero middle coinvariants after adjoining them successively, even if the original coinvariants contained torsion. The cokernel comparison is the integral Thom–Sebastiani/Milnor formula already used for the rectangular $K_{a,b}$ circulation lattice. [Tensor axes and topological inputs](HOMOLOGY.md)

For the original lattice, $m=36$ and $\operatorname{rank}M^h=162$. This proves the displayed 19-torsion group and zero middle homology after the second axis. A Brieskorn link in these dimensions is highly connected and has no other possible reduced homology below the top once the middle cokernel vanishes, so the resulting 11-link is a homotopy sphere bounding its parallelizable Milnor fiber. Adding any number of quadratic axes before the coprime pair leaves the old monodromy period dividing 36. The same proof still gives a homotopy sphere after the pair.

### Which smooth structure the clock pairs produce

For an axis pair $(a,b)$ prime to 36 and to each other, count tuples $1\le k_i<d_i$ over the seven exponents $d_i\in(D,a,b)$ by the integer part of $s=\sum k_i/d_i$. No such $s$ is integral. The Brieskorn signature formula sums $(-1)^{\lfloor s\rfloor}$. The smooth class in $bP_{12}\simeq\mathbb Z/992$ is the signature divided by eight, up to the choice of orientation generator. [Signature and order of the group](https://math.unm.edu/~cboyer/papers/bgkt.pdf) · [Classical invariant and orientation convention](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/seade.pdf#page=44)

| Two added exponents | Milnor signature | Signature/8 modulo 992 | Order of the smooth 11-sphere |
|---|---:|---:|---:|
| 19 and 37, the 56-site split | −614,176 | 604 | 248 |
| 5 and 17, the octahedron–cube pair | −71,240 | 23 | 992 |
| 257 and 65,537, the icosahedron–dodecahedron pair | −14,707,502,960 | 18 | 496 |

In particular the first Platonic polar pair gives a **generator** of $bP_{12}$ and the second gives an element of index two in the sense that its generated subgroup has index two. The counts in the first row, grouped by floors 1 through 5, are $25{,}189,810{,}356,2{,}184{,}510,810{,}356,25{,}189$. The replay uses integer endpoint division to sum out the last coordinate in each row, including the largest pair. Run `python3 -B 05-knowledge/results/prime_cycle_surfaces_20261207/suspension_signature.py`.

For all three pairs, adding any odd number of quadratic axes gives a **standard** sphere. Indeed the two added exponents are isolated vertices in Brieskorn's common-factor graph, even after adjoining the quadratics. In dimensions $4k+1$ the Kervaire alternative with nonzero Arf invariant requires precisely one isolated vertex of the specified residue type. Equivalently an odd number of quadratic suspensions negates the monodromy, so the new Alexander value at $-1$ is the old value at $+1$ up to sign, namely $\pm1$. Levine's criterion gives zero Arf invariant. Apply this at 25 to get the claimed smooth 61-sphere independently of the classification that *all* homotopy 61-spheres have standard smooth structure. The integer 56 here measures total physical clock size; a hypersurface link of this kind always has odd real dimension. [Brieskorn and Levine criteria](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/IJOPCM/files/IJOPCM7.pdf) · [Smooth-dimension classification and its separate scope](DIMENSIONS.md)

## Infinitely many inequivalent 19-clocks on this same standard sphere

**PROVED.** Keep the exponent 19, the five original ranks and the whole hidden chessboard space. Replace 37 by any prime $l\notin\{2,3,19\}$. The resulting link is again standard $S^{61}$. Rotate the complex 19-coordinate by $e^{2\pi i/19}$ and fix the other coordinates. These are effective smooth $C_{19}$ actions, free away from their codimension-two fixed sets. The fixed set $B_l$ is a connected 59-dimensional link with
$$
                           H_{29}(B_l;\mathbb Z)=(\mathbb Z/l)^{162}.
$$
All other reduced integral homology below the top vanishes. Thus for distinct primes $l$ the actions on $S^{61}$ cannot be conjugate, even by homeomorphisms that relabel the abstract group. For the original $19,37$ pair the order-37 rotation conversely has $(\mathbb Z/19)^{162}$ in its fixed set's middle homology. In particular the smooth standard sphere admits infinitely many inequivalent 19-clocks here, each with a fixed set that is a mod-19 homology sphere and is distinguished integrally. This is a specialization of the classical Brieskorn cyclic-action construction. [Brieskorn spheres and the generalized Smith conjecture](https://projecteuclid.org/journals/michigan-mathematical-journal/volume-47/issue-2/A-note-on-Brieskorn-spheres-and-the-generalized-Smith-conjecture/10.1307/mmj/1030132537.pdf)

Indeed fixing the 19-rotation sets $u=0$. The 25 quadratics negate the old monodromy. The original monodromy has multiplicity 162 at *both* signs. To see this start at $(2,3)$, whose two eigenvalues are primitive sixth roots, giving zero at both signs. When the next exponent $m$ is divisible by the previous period, tensoring with $I_m$ changes the multiplicity of each $m$th root from $a$ to $\operatorname{rank}(M)-a$. The successive multiplicities of both signs are $2,8,162$. Now apply the one-coprime-axis theorem to $l$. The Milnor link connectivity and duality give the other asserted groups.

**Which phase relabelings are geometrically available?** On these standard 61-spheres the only multipliers of the abstract 19-clock induced by a smooth normalizing diffeomorphism are $+1,-1$. At every fixed point the normal two-plane is the complex $u$-coordinate, with rotation weight one. A normalizing diffeomorphism inducing multiplier $a$ would identify the real rotation representations of weights 1 and $a$, forcing $a=\pm1\bmod19$ by their eigenvalues. Complex conjugation realizes inversion since all polynomial coefficients are real. Thus the balanced inverse-Collatz multiplier $14=4/3\bmod19$, which is realized on the 37-site frequency board, has a concrete local obstruction here. More generally, at a fixed point of the normalizer, or on a fixed component carried to itself with constant isotropy type, a faithful normal representation supporting this multiplier needs at least nine nontrivial real two-planes: 14 acts transitively on the nine nonzero weights modulo sign. The resulting lower bound of **18 real normal dimensions** is sharp in linear representation theory, as shown by the augmentation subspace of the real 19-site shift with its frequency decimations. [Actual cellular decimation](../nim39_fraction_dynamics_20261210/SHORTEST-19.md)

## The shape of the chessboard decides whether the sphere is exotic

**PROVED using the cited $bP$ invariants.** Replace the square by an $a\times b$ chessboard, $a,b\ge3$, keeping all four line families and any one of the three exponent pairs in the signature table. The resulting link is a homotopy sphere of dimension
$$
                  11+2(a-3)(b-3).
$$
It is standard **if and only if both board sides are even**.

The same polynomial divisibility argument gives exactly $j=(a-3)(b-3)$ quadratic directions, including zero for a side of length three. For odd $j$ the preceding Arf-invariant argument gives the standard sphere. For even $j$ each quadratic contributes $1/2$ to every spectral sum, so the signature changes by just $(-1)^{j/2}$. The class now lies in $bP_{4m}$ with $m=3+j/2$. The Kervaire–Milnor order is divisible by $2^{2m-2}$ and hence by 16 here. The three base signatures divided by eight have 2-adic valuations $2,0,1$ in table order, so none of these classes can vanish at any even $j$. [Order formula for $bP_{4m}$](https://annals.math.princeton.edu/wp-content/uploads/annals-v162-n1-p11.pdf#page=12)

For these rectangles the scan rank is $ab-(a-3)(b-3)=3(a+b)-9$. Hence rank 39 means $a+b=16$. Among **all rectangular boards of rank 39**, the 61-link is the maximum possible dimension and equality forces the $8\times8$ square. Up to exchanging sides the whole family is:

| Board | Hidden dimensions | Link dimension | Smooth type for all three pairs |
|---|---:|---:|---|
| $3\times13$ | 0 | 11 | Exotic |
| $4\times12$ | 9 | 29 | Standard |
| $5\times11$ | 16 | 43 | Exotic |
| $6\times10$ | 21 | 53 | Standard |
| $7\times9$ | 24 | 59 | Exotic |
| $8\times8$ | 25 | 61 | Standard |

Thus 61 is forced by maximizing the genuine joint kernel at fixed scan rank. Its occurrence is independent of any choice of a basis for that kernel.

### The companion sphere of real dimension 56

There is an independent linear construction on the *same marked clock data*. Take the real register spaces on the 19 and 37 sites. Their direct sum $W$ has dimension 56 by the two sharp clock minima. Its one-point compactification is the standard representation sphere $S^W=S^{56}$. Add one real coordinate for each of the original five simplex ranks. One-point compactification sends this direct sum to the smash product $S^{56}\wedge S^5=S^{61}$. This gives a linear model for the two dimensions 56 and 61 alongside the nonlinear link construction.

Mark site zero and the frequency-one Fourier two-plane in each register. Rotate that plane through $2\pi/19$ or $2\pi/37$ and fix its complement. The resulting linear $C_{19}\times C_{37}$ action on $S^{61}$ has a fixed $S^{59}$ for each cyclic factor and a common $S^{57}$. Its local normal rotation weights and the dimensions of its fixed loci coincide with those in the link construction. Nevertheless the two actions cannot be topologically conjugate: the nonlinear order-19 fixed locus carries $(\mathbb Z/37)^{162}$ in degree 29, and the linear one carries none. This constructs representatives of both dimensions without inferring the general smooth-sphere classification from the ranks.

In fact the common nonlinear fixed locus has $H_{28}=\mathbb Z^{162}\oplus(\mathbb Z/2)^8$. Fixing both rotations drops the two added prime axes. In the remaining Milnor representation the original quadratic and the 25 chess quadratics contribute an even number of sign factors; discard them to compute coinvariants using $I_3\otimes I_6\otimes I_{18}\otimes I_{36}$. The successive fixed ranks are $0,2,8,162$. For $I_3\otimes I_6$ the coinvariants are torsion-free, since the norm on $I_3$ is zero. The next tensor therefore has full norm image in its rank-eight fixed lattice by the augmentation-sequence identity. The last degree 36 doubles that norm and introduces exactly eight copies of $\mathbb Z/2$. [Integral norm and coinvariant identities](HOMOLOGY.md)

A variant attains the lower bound of 18 normal dimensions for the balanced multiplier by a smooth affine group action on standard $S^{61}$. Its translation-fixed set is an exotic $43$-sphere. On the original codimension-two construction the multiplier instead costs at least five turns in absolute meridian winding, and an explicit five-sheet cover attains this. [Sharp smooth realization and branched alternatives](BRANCHED-CLOCKS.md)
