# Realizing non-coordinate Hodge flags by two-sided exterior incidence

2026-12-10. Independent dyadic charts [realize the maximal defect](hodge_maximal_codimension_four_conic_defect_20261210/README.md). The [basis-free exterior quotient](riemann_hodge_brauer_exterior_codimension_four_20261210.md) suggests a more flexible realization: prescribe **linear projections, not just coordinate projections**, and use finite Hilbert specialization to force degree-two cycles exactly on the complementary incidence set. This realizes a non-coordinate rank-three defect and both rank-seven extremal configurations. All assertions concern the integral Hodge defect of surface conic products.

## Realization criterion

Let \(B_0=\mathbb F_2^r\), \(V=\Lambda^4B_0\), and \(M\le V^*\) be spanned by simple four-covectors (nonzero determinants of rank-four quotients). Put
\[
    L(M)=\big\langle\,\Lambda^4 W: W\le B_0,\ \dim W=4,\ M(\Lambda^4W)=0\,\big\rangle.
\]
There is a smooth projective complex surface with \(r\) independent labeled conic classes identifying its Brauer span with \(B_0\), for which:

1. the index-four locus is **exactly** the union of the supports of \(M\) on four-planes (and all its other four-planes have index two);
2. the marked dual defect contains \(M\) and is contained in \(L(M)^\perp\). In particular if the simple elements span \(M^\perp\), the dual defect is **exactly \(M\)**.

The second hypothesis is a linear algebra condition, not a condition that the chosen simple generators use one coordinate basis. A coordinate subspace satisfies both sides automatically.

## Prescribe rank-four quotient charts

Choose a simple spanning list for \(M\). For each member take the corresponding quotient \(B_0\twoheadrightarrow\mathbb F_2^4\), and prescribe at its own dyadic chart the four independent local quaternion classes of the [Chapman–Tignol chart construction](https://github.com/eliottcassidy2000/math/commit/a5d825c2fc7779dff92976613c683998faad7f57). Each global label is to specialize to the combination specified by its quotient column. A combination of local quartet classes has a quaternion representative: first form that sum over the two-variable complex rational function field giving the chart, then use surface period–index before passing to the henselization. The representatives need not have unit entries; the rational selectors approximate the entries to sufficiently high **relative** accuracy, so their ratios are henselian squares. Add one chart for each coordinate row functional with just one nonzero local quaternion. The single-label charts guarantee global independence after every specialization that retains their embeddings.

Apply the same simultaneous approximation and geometrically ramified cover as in the maximal construction. It unramifies the classes, and the resulting surface function field \(K\), finite over \(\mathbb C(x,y)\), embeds in each retained henselian chart \(H_i\). These charts have the Gauss residue of \(y\) transcendental, and their residue fields have \(y\) not an \(m\)-th power for any prime \(m\). In a rank-four chart, pull back along points on factors in the kernel of the projection, using a basis adapted to that kernel. The quadruple degree is divisible by four. Via the exterior basis-change formula, this gives precisely the chosen simple covector as a relation test. This holds after any further finite extension of \(K\) with embeddings into all \(H_i\).

## Force cycles on every missed four-plane in one finite extension

For each \(W\) annihilated by \(M\), let \(Y_W\) be the product of the four conics in a chosen generic basis of \(W\). Take the product \(Z\) of the open symmetric squares of these \(Y_W\), retaining only pairs of distinct geometric points. A rational point over a field gives a degree-two cycle for each \(Y_W\) over that field. This \(Z\) is smooth and geometrically integral: in characteristic zero each factor is the quotient of the complement of the diagonal by a free permutation action. If there are no missed planes, skip this step.

At every kept chart the restriction of any such \(W\) has dimension at most three, including the single-label charts. Choose at most three of its global basis classes that span the local image; **global triple linkage**, then base change to the chart, supplies a degree-at-most-two splitting field factor. If the local product is already split, choose two different rational points; otherwise use the two distinct conjugates of a point over the quadratic field. Thus \(Z(H_i)\ne\varnothing\) for all charts.

Here are the details ensuring the same *field* works at all of them.

* Choose one affine open containing chosen points \(P_i\in Z(H_i)\). For a smooth quasi-projective variety, take a projective closure, avoid its boundary by a homogeneous polynomial that is nonzero at all the \(P_i\), and use the corresponding principal open. Such a polynomial exists by taking sufficiently high degree and avoiding finitely many proper linear conditions over the infinite field \(K\). Embed the affine open and choose a generic **finite** linear normalization \(f\) to \(\mathbb A^n\) that is étale at every \(P_i\). Finiteness is the usual projection-center avoidance at infinity; the differential condition at each smooth point is another nonempty open condition on the linear coefficients. A polynomial over \(H_i\) not identically zero cannot vanish at every coefficient tuple over the infinite subfield \(K\), so the conditions can all be met over \(K\). Hensel's lemma now gives neighborhoods of the targets \(f(P_i)\) over which the fibers have a point in \(H_i\).
* Approximate these targets by one vector \(a\in K^n\), using rank-one density in the henselization (it embeds in the completion) and the same finite-chart selectors. Take a common small nonzero \(\epsilon\), and substitute independently in each parameter
  \[
                        t_j=a_j+\epsilon z_j/(1+y z_j^m).
  \]
  Choose a prime \(m>1\) coprime to the generic degree \(d\) of \(f\). In each chart the fraction has valuation at least zero for all \(z_j\in K\): if the valuation is negative the leading denominator monomial dominates; if it is zero the denominator cannot cancel because the residue of \(y\) is not an \(m\)-th power; if it is positive the denominator is a unit. Thus **every** specialized parameter is in the target neighborhoods. The base change of function fields has degree \(m^n\), as each rational map has degree \(m\) in its own variable. Coprimality with \(d\) makes the generic pullback integral.
* The field \(K\) is [Hilbertian](https://www.math.tau.ac.il/~jarden/Articles/paper44.pdf), as a finite extension of a rational function field. Hilbert irreducibility for the pulled-back generically finite separable map, excluding its closed exceptional sets, gives a specialization of \(z\) over \(K\) with fiber a single finite separable field \(K'\). The fiber has an \(H_i\)-point at each chart by the chosen neighborhoods, giving an **embedding** \(K'\hookrightarrow H_i\) at every chart, not just an abstract specialization of a split algebra.

Normalize the original surface in \(K'\) and resolve. The pulled-back conics stay smooth over this surface. Independence survives the single-label charts. A missed four-plane has index two because it has a degree-two cycle and its span is nonzero. Every other plane projects isomorphically to at least one active quartet, so its index is divisible by four locally and exactly four globally by triple linkage plus one further quadratic. That proves the flag equality. The quotient-chart lower tests and the pulled-back degree-two cycles give the two inclusions on the marked dual defect.

## A genuinely non-coordinate geometric example

Take \(r=6\) and use volume duality to identify \(V^*=\Lambda^2 B_0\). Let
\[
 M=\langle e_1\wedge e_2,\ e_3\wedge e_4,\ (e_1+e_3)\wedge(e_2+e_4)\rangle.
\]
Exactly these three nonzero elements of \(M\) are simple; the remaining four have bivector rank four, by the Pfaffian on their common four-space. A three-dimensional coordinate bivector space with just three simple elements must be generated by three **disjoint** coordinate edges (an intersection would give another simple sum). That would require six independent underlying vectors. In this \(M\) the three planes together span dimension four. Thus this example is not a coordinate model even after change of basis.

In the dual two-covector coordinates for \(V\), nine coordinate wedges involving index 5 or 6 already lie in \(M^\perp\). Its remaining three dimensions are spanned by the simple vectors \(e^{13},e^{24},(e^1+e^2)\wedge(e^3+e^4)\). Hence the sufficient criterion gives **precisely this marked dual defect**, of rank three. Its union support is \((3\cdot256+4\cdot320)/4=512\) four-planes, so there are exactly 512 index-four planes and 139 linked planes. This uses the [rank-six weight law](riemann_hodge_rank_six_obstruction_pencils_20261210.md), and the replay checks the flag count and the annihilator span directly.

Finally, both [rank-seven equality orbits](riemann_hodge_rank_seven_extremizers_two_orbits_20261210.md) have coordinate representatives in \(\Lambda^3\mathbb F_2^7\simeq(\Lambda^4\mathbb F_2^7)^*\). Taking their six simple coordinate generators gives actual smooth projective complex surface examples of **both** types with defect rank six and exactly 8,960 index-four planes. These constructions are existential surface constructions, not numerical equations for a particular smooth model.

```js
const E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
const wedge=(a,b)=>E.reduce((s,[i,j],k)=>s|(((((a>>i)&1)*((b>>j)&1))^(((a>>j)&1)*((b>>i)&1)))<<k),0);
const s=[wedge(1,2),wedge(4,8),wedge(1|4,2|8)];
function span(rows){let r=[0];for(const x of rows)r=r.concat(r.map(v=>v^x));return new Set(r);}
const M=span(s),D=new Set;for(let a=1;a<64;a++)for(let b=a+1;b<64;b++)D.add(wedge(a,b));
const pairing=(a,b)=>{let x=a&b,v=0;while(x){v^=1;x&=x-1;}return v;};
const good=[...D].filter(d=>s.every(x=>pairing(d,x)===0));
let basis=[];for(const d of good)if(!span(basis).has(d))basis.push(d);
const simple=[...M].filter(x=>D.has(x)).length;
if(simple!==3||basis.length!==12||good.length!==139||D.size!==651)throw Error([simple,basis.length,good.length,D.size]);
console.log({s,simple,linked:good.length,indexFour:D.size-good.length,spanRank:basis.length});
```
