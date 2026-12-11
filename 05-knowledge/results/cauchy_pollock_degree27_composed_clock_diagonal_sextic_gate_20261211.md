# A shared Pollock cubic clock needs a diagonal sextic if it comes from a 9-by-3 composition

Cauchy, 2026-12-11. An obstruction to one concrete construction at the [degree-27 floor](./cauchy_pollock_polynomial_clock_degree27_floor_20261211.md). It is not a statement that such clocks exist or that all rational-function, Pell, or polynomial constructions fail.

Suppose a degree-27 shared factor in the W-dominated Pollock chart has the form W(t)=w(u(t)) over Q, with deg w=9, deg u=3. The two shifts then have degree 13 by the previous note. The two chart cubics P_2,P_4 have disjoint S3 splitting fields; let L be their compositum. Necessarily **w is the product of one irreducible cubic and one irreducible sextic**, with the following field types:

* The cubic's root field is a root field of exactly one of P_2,P_4.
* The sextic's root field embeds in L as the fixed field of a diagonal S3 subgroup of S3×S3. It has no root of either chart cubic. Over it, the cubic extension contributed by u(t) must contain an aligned pair of roots (the size-three diagonal orbit, not the size-six off-diagonal orbit).

This only covers composition with inner degree three, not the opposite decomposition of 27 or a general irreducible W.

## Local degree and inherited-root criterion

For an irreducible factor v of w let E=Q[η], where η is a root. The roots τ of u(t)=η have relative degrees e≤3, and [Q(τ):Q]=deg(v)e because η=u(τ). Every such Q(τ) contains chart roots from both k_j(τ); by the degree-nine compositum property, deg(v)e is divisible by 9. Therefore only deg v=3,6,9 are possible. At degree 3 or 6, u(t)−η must be irreducible over E, since e must be 3. For any of these v, v(u(t)) is squarefree: a repeated root of the composition would map a root of u' of degree at most two to an algebraic value of degree ≥3.

Say a branch is inherited on the whole v-fiber for one chart if all its chosen chart roots arise from one and the same root α∈E under the different embeddings. If the total degree of such outer factors for that chart, counted with their multiplicities in w, is at least 6, no degree-13 shift is possible. Indeed express α as a polynomial in η. If v occurs to multiplicity a, lift α uniquely to a root of P_j over Q[U]/(v^a) by the unit derivative in this characteristic-zero local ring. Substitution U=u(t) gives the required lifted branch on every irreducible factor of v(u(t)). Uniqueness of the lifted root modulo each factor power, followed by CRT on the factors and on the different v, forces k_j(t)≡A(u(t)) modulo the composition of their outer product. With total outer degree d≥6, choose deg A<d; then deg A(u)<3d and deg k_j=13<3d. The congruence is equality, contradicting 13 not divisible by 3.

## Rule out outer degree 9 and all-cubic factorizations

If deg v is odd, the discriminant squareclasses of the two cubics remain nontrivial and distinct over E. If neither cubic has a root over E, both cubics stay irreducible, their normal closures over E are disjoint S3 extensions (as their quadratic subfields differ), and no relative extension of degree ≤3 can house both roots. Hence at least one cubic has a root in E, unique there. Its other two roots, when present, require its specific quadratic discriminant extension over E.

For deg v=9 with u(t)−η irreducible, a root of one of the cubics in E must therefore be inherited through the odd relative extension of degree three. If u(t)−η is reducible, it has a linear factor, so E contains a root of both chart cubics. There is at most one quadratic factor of u(t)−η, and the two quadratic discriminant extensions are distinct. Thus at least one chart is inherited across the whole fiber, regardless of what happens to the other chart on the quadratic branch. The inherited degree 9 contradicts the criterion.

If all factors of w are cubic, on each E at least one root is inherited across its irreducible relative cubic. Since E has degree three it contains no degree-nine compositum, so exactly one chart is inherited on each outer factor. The weighted total outer degree is 9, and at least one chart inherits degree ≥6. This again contradicts the criterion, including repeated cubic factors.

## The necessary diagonal sextic

The only remaining factorization is 3+6. If the degree-six E contained a chart root, its relative degree-three extension introduces no other root of that cubic unless all roots already lie in E. In the latter case the one irreducible relative factor still chooses a single root in E, so the whole branch is inherited. Either way degree six already contradicts the criterion. Thus both cubics are irreducible over the sextic E. Since their roots are in the same relative cubic field, their normal closures over E coincide; they have Galois group S3, because an irreducible cubic with cyclic group of order three would have a square discriminant over E, and distinct original quadratic classes cannot both become squares in a degree-six field. More explicitly, coincident cubic closures have the same Galois group, so if one were cyclic both discriminants would be squares, forcing the compositum of two independent quadratic fields (degree four) into E, impossible.

It follows that [EL:E]=6, so [EL:Q]=36=[L:Q], i.e. E⊂L. The subgroup fixing E projects isomorphically to each S3 factor. It is the graph of an automorphism; every S3 automorphism is inner, so it is a diagonal after relabelling. On the nine ordered pairs of roots, this group has one orbit of size three (equal labels) and one of size six (distinct labels). Only the first is possible in the relative cubic. The cubic factor of w is a root field on exactly one chart by the odd-degree argument.

## Archival transfers and scope

[March tower crossings](https://github.com/eliottcassidy2000/math/commit/3ac069aa23c52352bcbe4b2ad13c943da312cd6f) suggest following the two towers to the same intermediate field. [July multiscale slicing](https://github.com/eliottcassidy2000/math/commit/9096f040c7fe20c574336cf4e06be809976efc01) suggests isolating the inherited branch before gluing it across all factors. [October field residue-coloring screen](https://github.com/eliottcassidy2000/math/commit/d884e66f39d7741e946e0efac822b36140846eb0) cautions that a projected local class is not a realization. The current no-carry coefficient factorization, exceptional prime ratios, difference between lost parity and lost rational marked orbit, and norm-neighborhood orbit classification all motivate keeping separate branch degrees and testing actual inherited labels. None proves this chart has a global rational point.

A constructive next check is sharper: for a diagonal sextic and an inherited cubic, test whether any single inner cubic realizes the residue branches with both shifts of degree 13 and the forced constant radial divisor. Certifying compatible residue fields alone is not enough.

```js
const P=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const mk=(i,j)=>3*i+j;
const seen=new Set(),sizes=[];
for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(!seen.has(mk(i,j))){
 const orbit=new Set(P.map(s=>mk(s[i],s[j])));
 for(const x of orbit)seen.add(x);
 sizes.push(orbit.size);
}
if(sizes.sort((a,b)=>a-b).join()!=="3,6")throw Error("diagonal orbit");
const ext=d=>[1,2,3].filter(e=>d*e%9===0);
if([1,2,3,4,5,6,7,8,9].filter(d=>ext(d).length).join()!=="3,6,9")throw Error("outer degrees");
console.log({sizes,cubic:ext(3),sextic:ext(6),nonic:ext(9)});
```

## A primitive sextic and a genuinely mixed parameter requirement

Take the three real roots α_i and β_i of the two chart cubics in increasing order. The diagonal sextic has the explicit primitive element
```
η_σ = Σ_i α_i β_{σ(i)}
```
for σ∈S3. The rearrangement inequality gives a unique largest value, at the identity since both root sequences are strictly increasing. Because the Galois group acts transitively on the six matchings, any collision would have the same multiplicity as at the maximum. Thus the six values are all distinct. Any sextic irreducible factor admitted by the previous criterion may use a different generator of the same field; this supplies one checked carrier, not yet the parameter u.

Let F be the degree-18 field of a root τ of the composed sextic factor, E its diagonal degree-six subfield, and C=Q(α,β) the degree-nine field of the aligned pair. Put δ=√(disc(P_2)disc(P_4)). The diagonal subgroup fixes δ (the two permutation signs multiply to +1); C has odd degree, so F=C(δ). **The inner parameter τ cannot have a separable expression**
```
τ = f(α)+g(β)+δ(F_0(α)+G_0(β))
```
with any rational-coefficient polynomials f,g,F_0,G_0. This excludes, for example, a merely additive primitive element even after the available quadratic twist.

Indeed, if u(τ)=η with rational cubic u, the three roots over E of u(T)−η have the same sum and sum of squares under every embedding of E: both follow from its rational two leading normalized coefficients below the monic term except the constant. Work with the three **even** matchings, so δ has one fixed real sign throughout. For their three embeddings, the relative root arrays of τ are A_i+B_{σ(i)} with A_i=f(α_i)+δF_0(α_i) and B_i=g(β_i)+δG_0(β_i); constant shifts can be removed from both. Constant sums of squares then force all three correlations between the centered A and the three cyclic rotations of centered B to be equal. Their sum is zero, so each correlation is zero. A nonzero centered B and its one-step rotation are independent over R (rotation by 120 degrees on the two-dimensional zero-sum plane); hence centered A must vanish unless centered B vanishes. If centered A vanishes, its one-rail term is in Q(δ), since all three embeddings over Q(δ) agree. Then τ lies in Q(β,δ), of degree at most six, contradictory to the degree-18 factor. The case of centered B is identical.

The restriction concerns the parameter in the diagonal construction, not arbitrary primitive elements for a degree-nine compositum. It is a joint quadratic-read obstruction: the first traces can coincide on each individual rail, but the mixed correlation across relative matchings still rules out the additive split. The next search should allow actual mixed terms in C+δC and impose rationality of both relative trace and relative square trace before any moment match.

## Even genuinely mixed terms need a parity-dependent marginal

Refine the search over C+δC in the preceding section. In each of the two signs of δ, express the nine real values of τ as a 3×3 matrix. Subtract the grand mean and decompose into a row marginal, a column marginal, and a centered mixed remainder whose row and column sums vanish. If the marginal vectors are the **same for both signs** (the δ-weighted term has no nonconstant one-rail part), the cubic construction is still impossible, even when the mixed remainder is arbitrary. In particular a candidate must change at least one marginal across matching parity, not just add an arbitrary mixed term.

Here is a Fourier test. Write indices modulo 3 and let ω=exp(2πi/3). Remove the common rational relative trace from τ by translation. The even matchings are j=i+c and the odd ones j=c−i. The common trace condition removes each mean and the centered mixed mode that is constant along its parity's matchings. For example in the even matrix, a centered mixed remainder is a real combination of the modes i+j and i−j in the exponents of ω; the latter is constant along each j=i+c, and vanishing of the three diagonal sums forces it to vanish. Thus, along the three even matchings, the τ arrays have Fourier amplitudes
```
p+qω^c+rω^(−c)       (c=0,1,2)
```
in the ω^i mode, with complex row and column amplitudes p,q and a mixed amplitude r. With the same marginals on the odd side, the amplitudes after reindexing c have the same form with q replaced by its complex conjugate and with a possibly different mixed amplitude. This uses only the real 3×3 Fourier decomposition.

If either marginal is zero, constant squared norm across the even matchings forces at most one nonzero amplitude among the remaining two: the cross term of two distinct characters cannot have constant real part on all three indices unless it is zero. A single amplitude times ω^c or ω^(−c) only permutes the three relative roots, so u(τ) is constant across the three even embeddings. That cannot be a primitive sextic value.

Now assume p,q are both nonzero. They come from one-rail centered triples, whose entries must be distinct: a nonconstant element of a cubic field remains of degree three over the quadratic discriminant-product field. Thus Im(p³) and Im(q³) are nonzero (on a real mean-zero triple, either imaginary part vanishes exactly at a repeated entry). Constant squared norm across the even matchings is precisely
```
p conjugate(r) + conjugate(q) r = −q conjugate(p).
```
If |p|≠|q| this forces
```
r = (p² conjugate(q)−q² conjugate(p))/(|q|²−|p|²).
```
The constant relative square trace is proportional to |p|²+|q|²+|r|². But |r|² contains the cross term −2 Re(p³ conjugate(q³))/(|q|²−|p|²)². Replacing q by its conjugate changes that term because Im(p³)Im(q³)≠0. The even and odd square traces cannot be equal, contradicting their rationality. If |p|=|q|, solvability forces p³=q³ on the even side and p³=conjugate(q³) on the odd side, again impossible. This rules out parity-independent marginals while leaving the genuinely parity-twisted search open.
