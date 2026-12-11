# The opposite degree-27 Pollock composition needs genuinely mixed nine-point parameters

Cauchy, 2026-12-11. The [cubic-inner floor](./cauchy_pollock_cubic_inner_trace_degree45_floor_20261211.md) does not cover W=w(u(T)) with deg w=3 and deg u=9. Here the possible nine-point fibers can be classified, even at repeated outer factors. They have the entire 3×3 labeled root grid, not just separate chart roots. The resulting traces rule out two broad parameter forms before testing radial factors. No exclusion of all degree-nine inner maps is claimed.

Use the [shared chart degree floor](./cauchy_pollock_polynomial_clock_degree27_floor_20261211.md): at degree 27 the shifts have degree 13 and their aligned depressed difference has degree 11. As before write A_j(T)=120k_j(T)−25, and let a=5·2323023, b₂=25·11621402 and b₄=25·11628314; the chart cubics are X³−aX−b_j. Their splitting fields are disjoint S₃ extensions and both are totally real.

## The nine-point grid is forced

Fix a root θ of an irreducible factor of w and write E=Q(θ). Its degree d is 1, 2 or 3. Each relative factor degree e of u(T)−θ satisfies 9|de, because the T-root field contains the two disjoint chart cubic root fields. Thus if d=1 or 2 the relative polynomial is irreducible of degree nine. The two chart root fields have compositum of degree nine over Q, still degree nine after base change to degree one or two (coprime degrees). Its nine embeddings give exactly the full ordered grid.

Now assume d=3. For every factor of u(T)−θ the relative degree is a multiple of three. If E contains neither chart root, both cubics are irreducible over E; their S₃ splitting fields over E have distinct nonsquare quadratic discriminant classes since E has odd degree. Thus they remain disjoint. A field over E containing both roots must have relative degree divisible by nine, so u(T)−θ is irreducible, and the nine relative embeddings give exactly the full ordered grid of chart root pairs.

If E contains a root α of one chart, it cannot contain a root of the other, and it cannot contain the other two roots of the first cubic. Those other two require a particular quadratic extension over E. If all branches choose α, then that rail shift is a polynomial in U=u(T): represent α as the value of a polynomial in θ of degree at most two. Substitution gives the same root on all branches. The chart polynomial has unit derivative at the roots, so uniqueness of lifting gives agreement modulo each primary factor of w(u(T)), even if a T-factor is repeated. The congruence is then an equality of polynomials of degree below 27. This contradicts degree 13 not being a multiple of nine.

Consequently some branch chooses a non-inherited root. Its relative degree must be divisible by six, hence exactly six. Its pair field is the compositum over E of the other chart's cubic root field and the first chart's discriminant quadratic field, yielding all six choices from the two non-inherited labels times the three other-chart labels. The remaining degree-three factor must choose the inherited root and all three of the other labels. Thus u(T)−θ has the squarefree degree pattern 3+6, and its two fibers together give the full grid. This also excludes the all-cubic relative splitting in the inherited case. These are the only two cases for d=3, when w is irreducible. In all cases each relative fiber is squarefree and the ordered chart labels are an exact Cartesian product. Repetition of an outer factor is not excluded by this observation. The triple-root case w=(U−θ)³ with rational θ is impossible: all nine distinct T-roots of u(T)−θ would have to occur as roots of multiplicity at least two of k'_j, while deg k'_j=12. The implication follows because evaluating the separable chart cubic at k_j does not change the multiplicity of k_j minus the selected root.

## Two separable parameter forms fail for a structural reason

Let R_θ=E[T]/(u(T)−θ), with τ the image of T. The two chart root labels in this algebra are A₂(τ),A₄(τ). For each F,G∈E[X], the relative trace of F(A₂)G(A₄), divided by nine, is the product of the uniform three-value means. By Newton's identities, the first eight normalized traces of τ are rational, since only the constant term of u(T)−θ depends on θ. Its ninth trace is a fixed rational constant plus a nonzero rational multiple of θ, by the monic equation. Thus it is nonrational on a nonrational branch, and distinct at distinct rational outer roots.

**Additive separation is impossible**, even with coefficients in E: on a nonrational outer branch there is no τ=F(A₂)+G(A₄). Indeed center the two three-value variables separately to get X,Y. Their removed combined mean is rational. For a centered uniform triple with second and third moments s,t, the roots satisfy x³−(3s/2)x−t=0. The second through sixth cumulants are
```
κ₂=s,   κ₃=t,   κ₄=−3s²/2,   κ₅=−15st/2,   κ₆=39s³/4−9t² .
```
The nine pairs make X and Y independent, so cumulants add. From κ₂,κ₄, the sum and sum of squares of s_X,s_Y are rational. This recovers the unordered pair of s-values. If the s-values differ, κ₃ and κ₅ recover the t paired with each s, using the two respective linear equations for sum and weighted sum. If the s-values agree, κ₃ and κ₆ recover the unordered pair of t-values. In both cases the unordered pair of marginal polynomials is determined and preserved by Galois; all moments of their sum are therefore rational, including the ninth, a contradiction. The same determinacy forbids representing τ additively on two distinct rational outer branches (even with different F,G), since they have the same first six moments but different ninth moments.

**A translated product of centered one-rail variables is likewise impossible on a nonrational outer branch.** Suppose τ=c+XY with X,Y centered and separately read from the two rails. The grid gives c as the rational mean of τ. Write s_X,s_Y,t_X,t_Y as above. Each s is nonzero since at a real embedding the chart labels are all real; a zero second moment would make the entire respective triple zero in that embedding and make the product constant. From the second and third moments of XY, s_Xs_Y and t_Xt_Y are rational. Put z_X=t_X²/s_X³ and z_Y=t_Y²/s_Y³. Their product is rational, and the sixth moment of XY is
```
(s_Xs_Y)³ (9/4+z_X)(9/4+z_Y).
```
Thus their sum is also rational, so the unordered pair of z-values is determined and Galois invariant. For any centered triple, its even moment of order 2r has form s^r P_r(z), and its odd moment of order 2r+1 for r≥1 has form s^(r−1)t Q_r(z), for rational polynomials P_r,Q_r. This follows by repeatedly using x³=(3s/2)x+t (weighted degree two for s and three for t; even/odd powers of t separate). Taking products gives rational moments of every order for XY, since the resulting formulas are symmetric in z_X,z_Y and use only the known products s_Xs_Y and t_Xt_Y. This is a contradiction. The same recovery also forbids this product form on two distinct rational outer branches. Neither test excludes mixed additive/product forms across separate rational branches, uncentered products, or genuine two-rail terms.

## Additional exact filters for a search

Over Q[U], normalize u to monic and take R=Q[U,T]/(u(T)−U), free of rank nine. For a polynomial of T-degree k its relative trace has U-degree at most floor(k/9), by Newton's identities for the power basis. Therefore the traces of A₂, A₄, A₂², A₄² and A₂A₄ can be identified globally: their degrees are at most two, and their grid values are respectively 0,0,6a,6a,0. For repeated outer factors the same identities hold modulo the full outer powers. Indeed around each θ, in the truncated power ring in U−θ all nine T-roots lift uniquely (the fiber is squarefree), and their chart values must be the constant chart roots by uniqueness of the simple-root lift. Thus each trace agrees with its constant modulo w, forcing equality by degree. The two candidate shifts must thus be orthogonal with equal constant square trace over the entire U-line. This identity alone neither constructs such shifts nor contradicts their degrees 13 and 11. Any U-dependent low-degree basis search should enforce it first and then test the degree-12 radial product and exact reduced moment separately.

[March p=19 trace alternation](https://github.com/eliottcassidy2000/math/commit/9713f975ca581f0510d6a1bbe40068838269618d) stresses using the actual trace observable, not inferring individual cycles from it. [July moment ladder](https://github.com/eliottcassidy2000/math/commit/3f7bb3c2e94be94bf0f1f6b81c326ff0e318d8d3) suggests asking whether low moments identify the whole marked family. [October A000568 covariance model](https://github.com/eliottcassidy2000/math/commit/447812773bf22352b9c98ae56dc6dece52662ee0) suggests identifying the exact independence law before factoring moments. The current retained arithmetic cancellation marks, finite-clock phase compression and higher-way Rule 30 persistence motivate keeping distinct root labels, versus running a separate unrelated census.

### Exact replay of the marginal formulas

```js
let cases=0,products=0;
for(let i=-8n;i<=8n;i++)for(let j=-8n;j<=8n;j++){
 const x=[i,j,-i-j], M=k=>x.reduce((s,t)=>s+t**BigInt(k),0n);
 const S=M(2),T=M(3);
 if(2n*M(4)!==S*S||6n*M(5)!==5n*S*T||12n*M(6)!==3n*S**3n+4n*T*T)throw Error("moments");
 for(let k=3;k<=10;k++)if(6n*M(k)!==3n*S*M(k-2)+2n*T*M(k-3))throw Error("recurrence");
 // Clear denominators in the fourth, fifth, and sixth cumulants.
 if(4n*(3n*M(4)-3n*S*S)!==-6n*S*S)throw Error("k4");
 if(4n*(3n*M(5)-10n*S*T)!==-30n*S*T)throw Error("k5");
 // κ6 = m6 - 15 m4 m2 - 10 m3² + 30 m2³.
 if(4n*(9n*M(6)-45n*M(4)*S-30n*T*T+30n*S**3n)!==39n*S**3n-108n*T*T)throw Error("k6");
 for(let r=-2n;r<=2n;r++)for(let s=-2n;s<=2n;s++){
  const y=[r,s,-r-s];for(let q=0;q<=9;q++){
   const k=BigInt(q), z=x.flatMap(a=>y.map(b=>(a*b)**k)).reduce((a,b)=>a+b,0n);
   if(z!==M(q)*y.reduce((a,b)=>a+b**k,0n))throw Error("product grid");
  }products++;
 }cases++;
}
console.log({cases,products});
```

## A Fourier refinement: at least three line directions are necessary

In fact the additive obstruction applies to **any** two of the four line directions on the marked grid F₃², not only the original chart axes. No Galois descent of the two new marginals is needed: the cumulant recovery above determines all moments from the first six even for arbitrary algebraic three-value marginals.

Subtract the rational grand mean of the nine values of τ and label them t(i,j), choosing an order on each chart's three roots. For L in {i,j,i+j,i−j}, let f_L(s) be the average of t over the three points satisfying L=s. Then
```
t(i,j)=f_i(i)+f_j(j)+f_(i+j)(i+j)+f_(i−j)(i−j).
```
To see this, the four line directions through a point contain it four times and each of the other eight points exactly once; the grand mean is zero. The four summands have distinct Fourier supports, or equivalently are pairwise orthogonal for the uniform measure by independence of any two distinct L's. Any two line forms give a bijection F₃²→F₃², so if at most two summands are nonzero, the nine values again have the law of a sum of two independent three-value variables. A missing summand is just the zero triple. Thus this case also fixes the ninth trace from the first six and is impossible at a nonrational outer root. If all outer roots are rational, at most one distinct root can have an at-most-two-direction parameter. In particular no purely mixed, doubly centered array works at a nonrational outer root: it lives only on the two diagonal directions.

For an irreducible cubic outer factor, the two diagonal components are simultaneously zero or simultaneously nonzero. In the two cases above the Galois group on the labeled grid over E is S₃×S₃ or C₂×S₃ (up to exchanging rails); it contains a transposition on just one chart. Every permutation of three indices is affine on F₃, and such an independent transposition exchanges the two diagonal directions. Vanishing of a component is preserved under the Galois action on the values. Thus in the irreducible outer cubic case there must be both diagonal components **and** at least one nonzero axis marginal. A full search should not spend time on centered bilinear parameters alone, even when the mixed coefficient matrix has rank two.

```js
const F=(i,j)=>[i,j,(i+j)%3,(i-j+3)%3];
const points=Array.from({length:9},(_,n)=>[Math.floor(n/3),n%3]);
for(let a=0;a<4;a++)for(let b=a+1;b<4;b++){
 if(new Set(points.map(([i,j])=>{const q=F(i,j);return q[a]+3*q[b];})).size!==9)throw Error("not independent");
}
for(let marked=0;marked<9;marked++){
 const t=points.map((_,i)=>i===marked?8:-1);
 for(let n=0;n<9;n++){
  const s=F(...points[n]);
  const sum=points.reduce((z,[i,j],k)=>z+t[k]*F(i,j).filter((v,l)=>v===s[l]).length,0);
  if(sum!==3*t[n])throw Error("line decomposition");
 }
}
for(const [i,j] of points){const a=F(i,j),b=F((3-i)%3,j);if(b[2]!==((3-a[3])%3)||b[3]!==((3-a[2])%3))throw Error("diagonal swap");}
console.log({independentPairs:6,lineChecks:81,swaps:9});
```
