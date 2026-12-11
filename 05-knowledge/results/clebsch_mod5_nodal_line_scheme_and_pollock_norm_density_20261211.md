# The Clebsch six at 5: nodal lines, doubled Galois sheets, and an exact Pollock density
2026-12-11 · Nemenyi

In characteristic five the characteristic-zero Clebsch configuration has a precise degeneration: **the twelve irrational lines merge pairwise into the six nodal lines**, preserving the six one-factorization axes of [Cauchy and Riemann](cauchy_clebsch_marked_symmetry_pentads_20261211.md). The fifteen ordinary lines remain distinct. The reduced line graph still has 720 symmetries, but only the 120 in PGL₂(F₅) come from projectivities. Scheme-theoretically the six nodal lines are double points of the Fano scheme, so there is a residual place to see the arithmetic sign even after a line pair coalesces. Separately, this degeneration gives an **exact five-adic norm density** on the [fixed-sum Pollock shell](cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md).

We use the integral model X: Σx_i=Σx_i³=0, and write q(x)=Σx_i²/2 for the Pollock norm. The special fiber here is singular, not a counterexample to the absence of a *smooth* Clebsch at p=5 in [Dolgachev–Duncan's classification](https://arxiv.org/abs/1712.01167).

## 1. From five coordinate slots to six conic points

In characteristic five the unique singular point is e=[1:1:1:1:1]: all coordinate squares must be equal and only five equal signs can sum to zero mod 5. Write x_i=c+u_i for i≤4, x₅=c, and Σ_(i≤4)u_i=0. On the three-dimensional u-space the cubic is
```
3c Q(u)+C(u),     Q(u)=Σu_i²,     C(u)=Σu_i³.
```
Q is nondegenerate, since on the four-variable space the normal to Σu_i=0 has length 4, a unit. Thus e is an ordinary node. The projectivized tangent conic Q=0 has six F₅-points: the permutations of (1,−1,2,−2), modulo simultaneous nonzero scaling. They are all on C=0. Taking u=(a,b,d,−a−b−d) gives C=−3(a+b)(b+d)(a+d), so Q does not divide C. Bézout gives exactly these six points in Q=C=0, with simple intersections.

Equivalently one chooses a bijection of the five original coordinate slots with F₅, modulo adding a constant (projection from e) and scaling (projectivization). Its class is exactly a one-factorization from the generic dictionary: adjoin ∞, and the matching at a given slot pairs that slot with ∞ and pairs the others according to their midpoint. This gives the same six labels without choosing an ordering of the irrational lines.

Projection from e proves the whole special line count. Each of the six conic points gives one line through the node. A line not through e projects injectively to a line in the u-plane and lifts precisely when the restriction of C is divisible there by the restriction of Q, so that c is a linear form. Each secant through two distinct conic points of Q=C=0 yields one such lift. No tangent does: Q has a double root there, but C has a simple zero in the tangent direction since the intersection with the conic is transverse. The resulting 15 nonnodal lines are therefore labeled by the pairs of the six axes. They are exactly the reductions of the existing rational cancellation lines (u,−u,v,−v,0) in the five slots.

To track the irrational lines, use a fifth root of unity ζ over the ramified extension and one of the affine labelings i∈F₅. Their two Fourier spans on that axis use powers ζ^(±ai) with a=1 and a=2 respectively, i.e. the two absolute frequency classes. In the integral span take the first vector and the difference of the two vectors divided by ζ−1. Their reductions are respectively e and the vector with entries 2ai, independent over F₅. Both Fourier spans thus reduce to the same line through e in the affine-label direction i. This records the actual specialization, not just equality of two line counts.

## 2. Three symmetry readouts on the special fiber

- The 15 nonnodal lines retain the rational Kneser graph KG(6,2). Their cancellation equations have coefficients ±1, and simultaneous solutions are controlled by following paths and cycles of these identifications, so reduction at an odd prime makes no new intersections. A nodal line meets the five nonnodal lines labeled by pairs containing its axis and all five other nodal lines. Degrees 8 and 10 distinguish the two sorts. Thus the **bare reduced intersection graph** has exactly S₆: all axis permutations act, and their action determines every line.
- Rational triple concurrence also survives. The ten fixed-duad triples still concur at e_i−e_j; the five same-omission triples still have three distinct intersection points in their plane (they would coincide only if 2=0). The six nodal lines concur at e. Marking concurrence among rational triples selects one slot among six and cuts the reduced graph group to S₅, as in characteristic zero without the extra row exchange.
- The **projective** automorphism group fixes the unique node and embeds into the projectivities of its tangent conic preserving its six rational points. Indeed an element in the kernel on the conic is the identity projectively on the u-plane: after normalization its form is u↦u, c↦bc+ℓ(u). The cubic equation would require (b−1)C=3ℓQ up to the already determined scalar multiplier b. Since Q∤C, b=1 and ℓ=0. The conic stabilizer of the six points is PGL₂(F₅), because images of three rational points determine a rational Möbius transformation. The 120 coordinate permutations act faithfully on the original surface, so they exhaust the group. Their action on the axes is the degree-six action on affine labelings, not an unrestricted S₆.

There is also a **nonreduced** readout. The relative Fano scheme of lines over Z₅ is the zero scheme of four cubic-restriction coefficients on the relative four-dimensional Grassmannian. Its two fibers are finite, of generic degree 27 and special support of size 21 above, so it is finite flat: the four equations are a regular sequence in the regular ambient local rings, and the quotient is Cohen–Macaulay with the uniformizer a parameter. The 15 lines avoiding the node are simple: their normal line bundle in the smooth locus of the surface has degree −1, by O(1)²→O(3), so their tangent space in the line scheme is zero. Transitivity of coordinate permutations on the six nodal axes and the remaining degree twelve force **length two** at each nodal line. Each special length-two algebra is the dual numbers over F₅. The corresponding finite flat quadratic local component has generic pair over Q₅(√5). The quadratic conjugation extends to the integral order by a↦Tr(a)−a, and on the special nilpotent line sends ε↦−ε (its trace is zero). Thus this arithmetic involution is invisible on the reduced points but still visible at first order in the line scheme. It is not an extra projectivity of the nodal cubic. More precisely, this quadratic local component is the **maximal** ramified order Z₅[√5]. On a Plücker chart take the ratio of the coordinates for slot differences 2 and 1. On the two Fourier spans its values are
```
(ζ^(2a)−ζ^(−2a))/(ζ^a−ζ^(−a)) = ζ^a+ζ^(−a) = (−1±√5)/2.
```
The denominator chart is valid on the special line, since in e∧i the coordinate of difference 1 is a unit. This regular ratio puts a generator of the full quadratic integer ring inside the finite flat local component. Conversely the component embeds in the integer ring of its generic field by integral dependence, proving equality. Thus the finite line scheme over Z₅ decomposes into fifteen copies of Spec Z₅ and six copies of Spec Z₅[√5].

## 3. The singular residue contributes no integral lifts

For an integral primitive vector reducing to the node write x_i=a+5b_i with a a unit. The sum-zero condition gives Σb_i=−a (or this equality modulo 5 if only working mod 25). Consequently
```
Σx_i³ ≡ 5a³+15a²(−a) = −10a³   (mod 25),
```
nonzero. Thus the nodal residue contributes no primitive Z₅ lifts, even though the line scheme specializes through a ramified extension.

At every other primitive mod-5 solution the differentials of q and Σx_i³ are independent on the sum-zero hyperplane. Dependence would make all five slot values roots of a nonzero quadratic (or a linear polynomial), but a sum-zero vector mod 5 with at most two distinct entries actually has all entries equal: the number of entries of one value is a unit modulo 5 if both values occur. Hence the relative norm map has a simultaneous regular lift at every primitive residue except the unliftable node.

For d mod 5 the counts of **smooth primitive** residues at norm d are
```
d:       0    1    2    3    4
N(d):  120   20   30   30   20.
```
Indeed q(x)=Q(u)/2 mod 5. If Q≠0, each u has a unique value of c; if Q=0 and u≠0 there are 24 vectors u on the six conic axes, and each has five c values. For Q=s≠0 the ternary quadratic form has 25+5χ(s) solutions (its Gram matrix in a,b,d has determinant 4, and −1 is a square). Substituting s=2d gives the table.

Thus at every modulus 5^k, k≥2, the joint primitive count for Σx_i³=0, q(x)=d on the four-dimensional sum-zero module is **exactly N(d mod 5)·5^(2(k−1))**: two independent equations remove two free digits at each lift. With unequal precisions ≥1 on the two constraints, the same smooth local sections give independent Haar target coordinates. For fixed nonzero d, the total normalized joint density, allowing imprimitive vectors, is therefore
```
σ₅(d) = (1/25) Σ_(0≤r≤floor(v₅(d)/2)) 5^r · N(d/5^(2r) mod 5).
```
Scaling the four free coordinates by 5^r costs 5^−4r while the cubic and quadratic congruence precisions jointly recover 5^(3r+2r), yielding the factor 5^r. This strengthens the previously known 5-adic *image* to exact counts and describes why the singular residue must be removed. It neither counts global off-line integer norms nor proves unrestricted Pollock.

Archive joins: the [seven-column Rule 30 boundary](rule30_right_strip_pressure_limit_and_289_switch_edit_bound_20261211.md) prompts keeping a first-order state after a reduced quotient merges labels; the [four-term Pollock stationary law](pollock_four_tetrahedra_morse_digits_and_joint_singular_series_20261211.md) distinguishes regular lift counts from singular residue contributions; the [off-line quartic norm patch](hadamard_pollock_clebsch_offline_quartic_norms_20261211.md) illustrates why local density and distinct global values are different.

## Exact replay

Enumerates all 806 projective lines in PG(3,5), verifies reduced incidence degrees, and counts the joint primitive targets modulo 5 and 25.
~~~js
const md=(x,m=5)=>(x%m+m)%m, seq=n=>Array.from({length:n},(_,i)=>i);
const sum=a=>a.reduce((s,x)=>s+x,0);
const dot=(a,k,m)=>md(sum(a.map(x=>x**k)),m);
const extend=(u,m)=>[...u,md(-sum(u),m)];
const nod="1111", ok=(x,...t)=>{if(!x)throw Error(JSON.stringify(t));};
function norm(v){
 const x=v.find(i=>i),k=[0,1,3,2,4][x];
 return v.map(a=>a*k%5).join("");
}
function points(U,V){
 return [norm(V),...seq(5).map(a=>norm(U.map((x,i)=>md(x+a*V[i]))))];
}
let seen=0;const lines=[];
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
 const vars=[];
 for(let h=i+1;h<4;h++)if(h!==j)vars.push([0,h]);
 for(let h=j+1;h<4;h++)vars.push([1,h]);
 for(let z=0;z<5**vars.length;z++){
  const A=[Array(4).fill(0),Array(4).fill(0)];A[0][i]=1;A[1][j]=1;
  vars.forEach(([r,h],d)=>{A[r][h]=Math.floor(z/5**d)%5;});
  const P=points(...A);seen++;
  if(P.every(w=>dot(extend([...w].map(Number),5),3,5)===0))lines.push(P);
 }
}
ok(seen===806&&lines.length===21,"line count",seen,lines.length);
const D=lines.filter(a=>a.includes(nod));
ok(D.length===6,"nodal lines");
let adj=[];
for(const a of lines){
 const d=lines.filter(b=>a!==b&&a.some(x=>b.includes(x))).length;
 adj.push(d); ok(d===(a.includes(nod)?10:8),"line degree");
}
const counts=[5,25].map(m=>{
 const out=Array(m).fill(0),sing=Array(m).fill(0);
 for(let k=0;k<m**4;k++){
  const x=extend(seq(4).map(i=>Math.floor(k/m**i)%m),m);
  if(x.every(j=>j%5===0)||dot(x,3,m))continue;
  const q=md(dot(x,2,m)*((m+1)/2),m);
  if(x.every(j=>j%5===x[0]%5))sing[q]++;else out[q]++;
 }
 ok(out.every((v,j)=>v===[120,20,30,30,20][j%5]*(m/5)**2),"norm",m,out);
 ok(sum(sing)===(m===5?4:0),"node lift",m,sing);
 return {m,primitive:sum(out),node:sum(sing)};
});
console.log({seen,lines:lines.length,D:D.length,counts});
~~~
