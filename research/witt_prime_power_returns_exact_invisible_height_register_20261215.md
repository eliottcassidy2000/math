# The exact height register for MC3 prime-power returns

[MC3's signed cycle group](https://github.com/eliottcassidy2000/math/blob/04523985285c3dc5f4eadba05695633940a05fa3/research/mc3-all-anchors-signed-gluing-by-lcm-projectors.md) has exact finite least-common-return gluing. The [new prime-square example](https://github.com/eliottcassidy2000/math/blob/6b6d8e92fb5e5e546e5c8726e3ccb0bc76a98949/research/witt-all-prime-square-returns-hide-any-squarefree-ghost.md) hides one noninteger ghost at a prescribed squarefree index. Here is a full coordinatewise criterion for **arbitrary prescribed prime-power exponents**. It identifies *which* coordinates need height and how much freedom each finite bank really leaves. In particular the previously ambiguous MC3 reference is the signed return comparison from the [functional-digraph cycle-division project](https://arxiv.org/abs/2504.11943), not a generic claim about factoring or PH.

## Visible and invisible coordinates

Use the completed signed necklace group W(Z), with ghosts G(n) and F_a acting by G(n)↦G(an). A list is integral iff
```
G(n) ≡ G(n/q) mod q^v_q(n)   for each prime q|n.
```
The criterion is the divisor Möbius formula in the [prime-return archive](https://github.com/eliottcassidy2000/math/blob/51e59a59f03de72074bb5766fd6182361217b6c8/research/witt-necklace-all-finite-gluings-no-global-integer-height.md). Fix finite positive exponents e_q, one for every prime q, and assume reports for F_(q^e_q) are separately integrally liftable and agree on every pair's least common return. Then the visible set V is the union of multiples of these anchors. Its complement is the exact divisor downset
```
I = {s≥1 : v_q(s)<e_q for every prime q}.
```
The reports specify a single integer value G(n) for n∈V; because V is upward closed, any two visible neighbors already satisfy the corresponding ghost congruence using a chart covering the parent.

For each s∈I and prime q set a=v_q(s), and define a residue using exactly one visible ghost:
```
r_(q,s) = G(s q^(e_q−a)) mod q^(a+1).
```

**Exact global criterion.** The family has a common integral lift iff for each s∈I there is an integer x_s such that x_s≡r_(q,s) mod q^(v_q(s)+1) for every q. If it exists it is unique. The tests for different s need not be solved jointly.

Necessity follows by stepping from s to its first visible successor along the q-ray; every step preserves the lowest modulus q^(a+1). For sufficiency assign G(s)=x_s. If both s and s/q are invisible, their first visible successor on the q-ray is the *same* index. Their assigned residues are therefore compatible with the internal ghost congruence. If n is visible and n/q is invisible, the only reason for visibility is v_q(n)=e_q: any other anchor, or a larger q-exponent, would make the parent visible. This is precisely the congruence just required on x_(n/q). A visible parent has no invisible child. All ghost congruences now hold, so Möbius inversion gives the integral carrier, and its reports agree by injectivity of the ghost map. Uniqueness follows because an integer difference divisible by every prime is zero.

## Finite fibers and the minimal family of height tests

Let S be a finite prime set and keep just its reports. Finite gluing supplies an integral lift by the signed projector theorem. For each globally invisible s, its exact possible values in such a lift form one congruence class modulo
```
P_(S,s) = Π_(q∈S) q^(v_q(s)+1).
```
The upper restriction comes from the displayed visible-successor congruence for q∈S. To attain each value of that class, the common kernel contains
```
K_(S,s) = Π_(q∈S) [q^(v_q(s)+1) C_1 − C_(q^(v_q(s)+1))].
```
This product is in the signed necklace ring; its q-factor is killed by F_(q^e_q), as v_q(s)+1≤e_q. Its s-th ghost is exactly P_(S,s). Add an integer multiple to any finite lift to realize the desired coordinate.

Consequently a uniform finite bound for each invisible coordinate, over all finite S, is necessary and sufficient. **Even the lifts certifying different coordinates may be different.** For a fixed coordinate the bounded sets of candidates have the finite intersection property, so each gives one required integer. The global criterion then does the simultaneous gluing. There is no such requirement on visible coordinates. For prime returns I={1}; for prime squares I is the set of squarefree indices.

No invisible coordinate can be discarded from this general theorem: for any prescribed s∈I, set every earlier ghost to zero, give G(s) its profinite coordinates 0 at primes dividing 2s and −1/2 at all other primes, and then choose every later ghost as the least nonnegative integer satisfying its incoming congruences. Those later choices exist by CRT and all lie below their index. The resulting profinite necklace gives ordinary integer reports: its visible ghosts are integers, and the integer necklace criterion holds at every prime. Each report is separately integrally liftable by the least-source section, since the image condition on a target bucket is just divisibility by the least allowed multiplicity. Any missing s residue at primes outside 2s forces 2x_s+1 divisible by all those primes, impossible. Every other invisible coordinate *passes its individual bound*: for a finite S its profinite integer value is one allowable representative by the exact finite fiber statement. Thus the coordinatewise tests are sharp as a family.

## Exact obstruction group

Collapse the repeated residues along each prime ray by keeping its q-free bottom index u∈I. Put Q=Π_(q prime, u∈I, q∤u) Z/q^(e_q), using the single boundary value G(u q^(e_q)) mod q^(e_q). Let B be the additive group of integer lists on I satisfying all ghost congruences internal to I. Define δ:B→Q by taking x_(u q^(e_q−1)) mod q^(e_q) on that ray. With D the group of compatible separately integrally liftable report families, there is an exact sequence
```
0 → W(Z) → D → Q/δ(B) → 0 .
```
Indeed the global criterion is exactly that the report's boundary residues lie in δ(B): the last hidden integer's residue determines the earlier ones by the internal congruences along the ray. To see surjectivity, take arbitrary prescribed residues in Q. For a hidden index, define its q-adic component to be the given residue representative on its q-ray, kept constant along all hidden levels. These profinite hidden ghosts satisfy all internal congruences. For each visible n, in increasing order, fill its ghost by CRT from the incoming congruences to its parents; on crossing into visibility along its q-ray the prescribed residue is enforced. This yields a profinite integral necklace with ordinary integer visible ghosts, hence separately liftable compatible integer reports as above. Thus the quotient records exactly the obstruction, not just a collection of necessary residue tests.

## Relationship to the wedge and to the source proof

The [marked multiplication wedge](https://github.com/eliottcassidy2000/math/blob/e907598fd8687b8bbdb731cc5b315779abbb15d5/research/frieze_wedge_factoring_certificates_and_alternation_seam_20261215.md) keeps two addresses; quotienting the pair changes which witness a local predicate needs. Here the exact analogue is the marks s and sq^(e_q−v_q(s)): strengthening or weakening the return bank changes the downset and hence the required height witnesses. The arithmetic operation is still composition of named returns, not folding quantifier ownership. This theorem is for **completed signed necklaces**. It does not turn signed gluing into nonnegative MC3 cycle division, collapse PH, or identify the released Project 11 coefficient ring with this carrier.

What the Project 11 comparison must supply, before borrowing the theorem, is a typed map that preserves the named successors *and* transports the height of each missing coordinate. A small height bound on whichever coordinate is easiest to evaluate is not sufficient.
