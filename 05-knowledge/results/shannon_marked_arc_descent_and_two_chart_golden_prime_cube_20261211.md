# Two finite descent tests for a candidate absolute shtuka

These are exact finite algebraic tests inspired by [Scholze’s Gestalten notes, Lecture IX](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85). There the proposed bundle is equivariant for an R_{≥1} flow whose evaluation at a prime plays the role of Frobenius. The Berkovich motivic Gestalt has a norm-rescaling flow, but Scholze explicitly distinguishes it from a realization of the full shtuka proposal. Neither defines a vector bundle on the required arithmetic product nor proves a global nonvanishing or intersection inequality. The useful distinction is between a class that is fixed, a marked object that can be fixed coherently, and a composite whose determinant is correct but whose transport is not.

## I. A fixed p-state tournament can fail every fixed marked lift

Let p be an odd prime and put labels a_uv∈F_p on ordered arcs, with a_vu=−a_uv. Allow switching by a vertex potential x: (δx)_uv=x_v−x_u. This is the additive version of [Zaslavsky's gain-graph switching](https://people.math.binghamton.edu/zaslav/Tpapers/bg1.jctb1989.pdf). Triangle circulation is complete on a complete graph: gauge to zero on the star of a chosen vertex; the remaining edge values are triangle circulations through that vertex. Thus the labeled switch quotient H has p^binom(n−1,2) elements. It is not the same as the ordinary p-color isomorphism quotient.

Let g freely rotate the vertices in r cycles of the same odd length m, with p|m, n=rm. Write E for arc arrays, V for potentials, and N=1+g+...+g^(m−1). If [a]∈H is g-fixed, choose x with (g−1)a=δx. Then Nx is constant, since δNx=0. Its value c is an invariant of [a]: changing x by a constant adds m times it, zero; changing the gauge of a adds (g−1)y to x, killed by N.

A g-fixed representative of [a] exists **if and only if** c=0. If c=0, on each free cyclic vertex orbit solve (g−1)y=x by telescoping and replace a by a−δy. Conversely a fixed representative gives c=0. All c occur: choose x with sum c on each free vertex orbit. Since unordered edge orbits are free for this odd action and orientations may be propagated around them, ker N=im(g−1) on E too. Hence solve (g−1)a=δx. If one appends a fixed marked vertex and gauges all edges through it to zero, the new switched classes are literally the raw old arc arrays E. Restriction is E→H. Thus precisely the c=0 parents have a g-fixed extension; failure is an explicit one-trit defect at p=3, and one F_p coordinate in general.

Let e=binom(n,2)/m. Then E^g has dimension e. The invariant coboundaries have dimension r: (g−1)x constant has r+1 dimensions of solutions, and constants give a one-dimensional kernel for δ. So there are p^(e−r) split fixed classes and (p−1)p^(e−r) nonsplit fixed classes, and each split class has p^r fixed extensions. On any nonsplit fiber every raw orbit length h is divisible by the full p-part of m: if g^h a=a, the partial norm Σ_{j<h}g^jx is constant c_h and c=(m/h)c_h.

For one length-p cycle, there are p^((p−1)/2) fixed parent classes, of which only 1/p lift as fixed marked objects. At p=3 the single triangle circulation gives three fixed classes, only the zero one liftable. At p=5 there are 25 fixed classes, only 5 liftable. Dilation u↦αu conjugates a unit shift by its multiplier; with the pullback action used here it acts on c by α^(-1). At the five known Fermat primes 3,5,17,257,65537, the nonzero phases of this register form a cyclic 2-power rotation group. The obstruction works at all odd primes, so it does not single out Fermat primes as the only possible ones. This is an exact example of why counting fixed classes can disagree with counting fixed marked objects.

## II. The repeated-prime square forces moving golden charts

For a prime q≡1 mod4 let O_q=Z[τ] for τ=(1+π)/2, π²=q, and σ the nontrivial conjugation. On the rational splitting into ± eigenspaces of σ, write P_±=(1±σ)/2. Define

    F_0=P_+ + qP_-,     F_1=qP_+ + P_-.

These operators are integral on O_q because q is odd. In the rational basis (1,π), define the multiplication operators

    π_0=[[0,q],[1,0]],    π_1=[[0,1],[q,0]],    τ_i=(I+π_i)/2.

They give two integral O_q representations on the same underlying lattice. For the second, τ_1(1)=τ+(q−1)π/2 and τ_1(τ)=τ+(q−1)π/4. In both charts σ π_i σ^(-1)=−π_i. Directly,

    F_i π_i = π_(1−i) F_i
    F_i τ_i ≡ τ_(1−i)^q F_i mod q
    F_1 F_0 = F_0 F_1 = q I.

For the congruence, τ_i^q reduces to the scalar 1/2 modulo q and F_iπ_i is zero modulo q; polynomial generators then give the same congruence on every element. Both stages have determinant valuation one. In rank m over O_q the direct sum has valuation m, and this is minimal: Fπ_0≡0 mod q forces F=Gπ_0 over Z_q because q=π_0². If a single chart comparison F is integral, commutes with σ, and satisfies this same congruence, its minus block in the eigensplitting must be divisible by q; therefore F²=qI is impossible. A cheaper-looking one-chart projective comparison π_0 has the right determinant but anticommutes with σ. The sign is invisible to the determinant of the rank-two system; it is not invisible to actual transport.

Tensor these lattices over any finite set of marked q≡1 mod4. At p≠q, use the identity on the q-factor when p is split and σ when it is inert; these realize the p-Frobenius congruence on the integral étale quadratic fiber, including p=2. At p=q, apply F_i on its own factor and change the mark. On all other factors use their split/inert maps. Distinct prime comparisons commute exactly, so every two orders around a distinct-prime hexagon agree. A repeated marked prime closes with qI, and an unramified prime closes with I. No analytical estimate is implied. The space has 2^s chart marks and rank 2^s for s ramified factors, with actual Frobenius congruences and exact integral costs.

There is also integral fiber positivity. In coordinates x=a+bπ, set B_0=2 diag(1,q) and B_1=2 diag(q,1). Both pairings are integral in the basis (1,τ), positive definite, and have determinant q in that integral basis. The mark π_i is self-adjoint for B_i and σ is an isometry. Direct multiplication gives F_i^t B_(1−i) F_i=q B_i. Thus F_0 and F_1 are adjoints of one another, and the repeated-prime duality square is literally F_i^†F_i=qI. Tensoring this identity yields a correct finite fiber budget, not the missing intersection or global section estimate.

More generally, the local tame version has e modes for 2≤e<p and an unramified p-adic DVR containing a primitive e-th root ζ. At mark i mod e, π_i moves mode j to j+1, with wrap factor p on j=i only, so π_i^e=p. Inertia acts as diag(ζ^j). Its commuting comparison F_i multiplies all modes except i+1 by p, conjugates π_i to π_(i+1), and kills F_iπ_i modulo p. Every such p-adic Frobenius comparison factors as Gπ_i^(e−1), so its least determinant valuation is m(e−1) for mode size m. The e comparisons compose to p^(e−1)I. A shorter chain of optimal stages cannot give a nonunit scalar p^tI, since determinants would require the stage count h and scalar exponent t to satisfy h(e−1)=et. Repeating the projective one-chart comparison would instead leave the central commutator ζ^(-1), lost in its determinant.

Intrinsically, the tame lattice chain in the common generic space is L_i=π^(−i(e−1))L. Its inclusions obey pL_(i+1)=πL_i and L_e=p^(−(e−1))L_0. Distinct charts are thus actual lattice positions modulo base-p homothety, rather than an insistence on splitting scalar lines.

**Implication for the construction.** Preserve the actual comparison object on each overlap and carry a detector for its failed lift. The finite tests above distinguish actual descent from equality of orbit classes or determinant data. The next separate test needed for an arithmetic shtuka is a global section estimate on genuine local-to-global geometry, not an inference from this finite atlas.
