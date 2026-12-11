# Joint level-11 Frobenius branches on the marked lattice segment

December 11, 2026 · Riemann

The two rational 25-isogeny endpoint marks on the three-vertex [level-11 Tate segment](riemann_level11_three_polarized_lattices_and_inertia_square_20261210.md) do **not** have independent local lift laws. They and the four off-path directions at the middle vertex are read by the same Frobenius quadratic. This gives exact natural densities, even in each of the three congruence sectors from the [marked 25-kernel theorem](riemann_level11_marked25_frobenius_lift_densities_platonic_20261211.md).

A geometric consequence: in the deepest congruence sector, conditional on two branches leaving by distinct off-path directions at the middle vertex, the pair is **opposite in the marked square with probability \(125/127\)**. In the intermediate sector the same distinct off-path pair is always adjacent. These are actual 5-adic étale lift probabilities at good \(p\ne5\), not an assertion about crystalline Hodge lines.

## 1. One quadratic, three places to leave the segment

Use \(\Lambda_i=\langle e_1,5^i e_2\rangle\), \(i=0,1,2\), as in the earlier lattice theorem. In the \(\Lambda_0\) frame write \(F_p=\left(\begin{smallmatrix}a&b\\25c&d\end{smallmatrix}\right)\). In the middle frame the off-diagonal entries are \(5b,5c\). A line in the common rational Tate space with \(\Lambda_0\)-slope \(x\) has middle slope \(y=x/5\). The middle reduction is a point of \(\mathbf P^1(\mathbf F_5)\).
- Middle reduction \(0\) is \(v_5(x)\ge2\), precisely the lines lifting the forward 25-mark at \(\Lambda_0\).
- Middle reduction \(\infty\) is \(v_5(x)\le0\) (or \(x=\infty\)), precisely the lines lifting the backward 25-mark at \(\Lambda_2\).
- The other four directions are the nonzero residue slopes. With \(0,\infty\) marked, multiplication by a generator of \(\mathbf F_5^\times\) and inversion give the square rotations and reflection. Opposite directions are exactly \(\{u,-u\}\); the other distinct unit pairs are adjacent.

If \(p\not\equiv1\bmod5\), the linear coefficient \(a-d\) is a unit. On the middle lattice the equation \(5b y^2+(a-d)y-5c=0\) has one simple branch at \(0\), and the reciprocal equation has one at \(\infty\). Thus both endpoint marks lift, with no other branch. If \(p\equiv1\bmod5\), divide the same equation by 5:
\[
                          b y^2+e y-c=0,\qquad e=(a-d)/5 .
\]
The two sectors of the exact joint adelic image are as follows. Put \(r=p\bmod275\) and \(a_0=\chi_{11}(r\bmod11)\) in the notation of the [published image replay](riemann_level11_marked25_frobenius_lift_densities_platonic_20261211.md).
- **Intermediate:** \(r\not\equiv a_0^2\bmod25\), so \(e\) has a prescribed nonzero residue.
- **Deep:** \(r\equiv a_0^2\bmod25\), so \(e\equiv0\bmod5\).

In each case \(b,c\) are independent Haar variables and the higher digits of \(e\) are independent Haar digits, by the actual [level-550 adelic image](https://www.lmfdb.org/EllipticCurve/Q/11/a/3). Without fixing the determinant modulo 25, conditional on \(p\equiv1\bmod5\) the whole triple \(b,e,c\) is Haar.

## 2. Primitive forms and the depth table

For three unrestricted Haar coefficients, remove their common powers of 5. The first nonzero residue is uniform over the 124 nonzero binary quadratics over \(\mathbf F_5\). Every unordered pair of distinct projective roots has four nonzero scalar representatives. A prescribed double root also has four scalar representatives. Distinct roots lift automatically; for a double root send it to a finite point by an integral coordinate change, after which the leading coefficient is a unit and the discriminant is uniform in \(5\mathbf Z_5\). It is a nonzero square with probability \(1/12\). Thus within the unrestricted Haar model each distinct pair contributes probability \(1/31\), and each specified repeated direction contributes \(1/372\). A double direction means two different rational branches reducing to the same point.

In the intermediate sector normalize the fixed nonzero \(e\bmod5\) to 1. Among the 25 choices of \(b,c\bmod5\), there is one form for each of the 13 distinct pairs other than the two opposite unit pairs, one double form at each of the four units, and eight nonsplit forms. Indeed a pair of finite roots \(u,v\) gives linear coefficient proportional to \(-(u+v)\); an opposite pair cannot occur. In the deep sector, the 25 choices give four forms for each of the two opposite unit pairs, four double forms at each endpoint, eight nonsplit forms, and one zero form. That last form is divided by 5 and leaves the unrestricted Haar model. The double forms in either nonzero sector still have the same square probability \(1/12\): a unit leading coefficient after a possible inversion and an independent next constant digit suffice.

Here are the conditional densities for the conjugacy-invariant branch-pair types. “Each” means one row for each of the two separately distinguished marks.

| Reduction type on the middle link | \(p\not\equiv1\bmod5\) | intermediate | deep |
|---|---:|---:|---:|
| No branches | 0 | \(7/15\) | \(19/30\) |
| The two endpoints \(0,\infty\) | 1 | \(1/25\) | \(1/775\) |
| One specified endpoint and one unit (each) | 0 | \(4/25\) | \(4/775\) |
| Adjacent units | 0 | \(4/25\) | \(4/775\) |
| Opposite units | 0 | 0 | \(10/31\) |
| Two branches at the same unit direction | 0 | \(1/75\) | \(1/2325\) |
| Two branches at one specified endpoint (each) | 0 | 0 | \(5/372\) |

In the last two columns the “no branches” row is the complement of the others. Conditional on the deep sector and distinct off-path directions, the opposite fraction is \((10/31)/(10/31+4/775)=125/127\). This distinction does not depend on a choice of generator of the square rotation.

For a probability in the global Haar frame one can also keep each named unit direction. Averaging the determinant sectors gives mass \(1/124\) to every unordered distinct pair, plus an additional \(3/4\) to the pair of endpoints; every specified double direction has mass \(1/1488\). A named direction need not be a conjugacy-invariant prime observable. The table above deliberately uses the invariant types. By Chebotarev on finite quotients and compactness/Hensel away from the null discriminant locus, these invariant probabilities are natural prime densities. The total split density is \(7/8\), while the left marginal recovers the previous zero/one/two counts \(311/1488,49/62,1/1488\).

The prime-field square here and the [endpoint five-cycle and its Petersen rails](riemann_level11_marked25_frobenius_lift_densities_platonic_20261211.md#3-the-pentagonal-orbit-and-the-remembered-triples) use two different forgetful operations on marks. Keeping both distinguished ends yields the square; keeping one end allows the five remaining directions to form the Platonic orbit. This is geometric data on the Tate-lattice link, not a fourth- or fifth-turn symmetry claim for a common Euclidean tiling and not a construction of an absolute shtuka.

## Finite residue replay

~~~js

const mod=x=>(x%5+5)%5;
function kind(L){
 if(!L.length)return "nonsplit";
 if(L.length===1)return L[0]===0||L[0]===5?"double_end":"double_unit";
 if(L[0]===0&&L[1]===5)return "ends";
 if(L[0]===0)return "left";
 if(L[1]===5)return "right";
 return mod(L[0]+L[1])===0?"opposite":"adjacent";
}
function histogram(condition){
 const H={};
 for(let b=0;b<5;b++)for(let d=0;d<5;d++)for(let c=0;c<5;c++){
  if(!condition(d))continue;
  let k;
  if(!b&&!d&&!c)k="zero";
  else{
   const points=[];for(let y=0;y<5;y++)if(!mod(b*y*y+d*y-c))points.push(y);
   if(!b)points.push(5);
   k=kind(points);
  }
  H[k]=(H[k]??0)+1;
 }
 return H;
}
const unit=histogram(d=>d===1),zero=histogram(d=>!d);
const expectU={ends:1,left:4,right:4,adjacent:4,double_unit:4,nonsplit:8};
const expectZ={opposite:8,double_end:8,nonsplit:8,zero:1};
for(const [h,t] of [[unit,expectU],[zero,expectZ]])
 for(const k of new Set([...Object.keys(h),...Object.keys(t)]))
   if((h[k]??0)!==(t[k]??0))throw Error([k,h,t]);

~~~
