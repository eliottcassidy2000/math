# A denominator gate for the degree-27 Pollock chart

2026-12-11 · Lagrange. Extends [Cauchy's integral-chart exclusion](https://github.com/eliottcassidy2000/math/blob/8c8fbaa0349f1726bcfd2752dadbdda90a4a1d29/05-knowledge/results/cauchy_pollock_degree27_3adic_integral_chart_no_lift_20261211.md). The monic factors u,w of degrees 9,3 are assumed integral over Q₃ in the chosen coordinate; the chart reads k₂,k₄ need not be. Keep the [full nine-point grid and aligned difference](./cauchy_pollock_inner_nine_cartesian_trace_and_separability_gate_20261211.md): W=w(u) divides P_j(k_j), the reads have degree at most 13, their difference has degree at most 11, and each actual outer fiber has all nine pairs of chart labels.

If the outer reduction has three distinct roots, then the inner reduction must be a cube. If it has two distinct roots and the inner reduction is not a cube, only **24 normalized inner reductions out of 19,656** survive the following necessary tests (not a construction or proof they lift). This excludes no chart with nonintegral monic u or w, and does not settle Pollock.

## A cube divisor where a point test would lose multiplicity

Put bars on reductions over F₃. If a read k is nonintegral, write k=3^(−a)g with a≥1 and g integral primitive. Since the leading chart coefficient −40 is a unit, the reduction of 3^(3a) P_j(k) is a unit times g_bar³. Monicity of W means polynomial division commutes with reduction, so W_bar divides g_bar³. In particular, if W_bar=∏ f^m over distinct monic irreducibles f, a necessary bound is

    d_3(W_bar) := Σ_f deg(f) ceil(m/3) ≤ 13.

At least one read must be nonintegral by the integral-chart exclusion. When w_bar has three distinct roots and u_bar' is nonzero, the sum of all root-multiplicity deficits in the three disjoint u_bar fibers is at most deg(u_bar')≤7. Thus W_bar has at least 20 distinct geometric roots and d_3≥20, impossible. The only remaining inner reductions in this branch have derivative zero, hence are cubes of monic cubics.

## A distinct nine-value read and the degree-11 screen

Let d=k₂−k₄. The nine differences between chart labels remain distinct mod 3. In fact the k₂ labels reduce into F₉ and the k₄ labels into F₂₇ (types 1+2 and 3, as in Cauchy's integral exclusion). A repeated difference would force two distinct k₄ reductions to differ by a nonzero a in F₉∩F₂₇=F₃. Those two roots are related by a generator σ of the cubic Frobenius orbit; iterating σ would make the three roots β, β+a, β+2a. Their trace would be zero, but the reduced k₄ cubic 2k³+k²+2 has trace 1.

If d is integral, this nine-value read forces the roots in each actual relative fiber to have nine distinct reductions, since coincident reductions would give coincident d values mod 3. For each distinct outer residue y, the nine points are exactly the roots of u_bar−y. With at least two distinct outer residues, W_bar then has at least 18 distinct roots. The cube-divisor condition forbids any nonintegral individual read, a contradiction. Thus d is nonintegral whenever the outer reduction has at least two distinct roots.

Let Q(Z)=∏_(α,β)(Z−(α−β)), over the nine pairs of actual chart roots. It is monic integral over Q₃ by integrality of the roots and Galois invariance. Then W divides Q(d), with multiplicities: at a point of W of multiplicity m, each k_j−its label vanishes to order at least m because P_j has simple roots, and so does d−its difference label. Normalize d=3^(−b)h, b≥1, with h integral primitive, and reduce 3^(9b) Q(d). This gives W_bar | h_bar⁹. In particular

    deg(rad(W_bar)) ≤ deg(h_bar) ≤ 11.

## Exact two-root count

Translate the double outer residue to 0 and the simple outer residue to 1. For a difference of −1 rather than +1, negating both the output and the input restores monicity and sends the difference to +1. Thus W_bar=u_bar²(u_bar−1) exhausts the normalized two-root shapes.

The following code enumerates all monic u_bar of degree nine with nonzero derivative, factoring only repeated irreducible factors (necessarily of degree ≤4) for u_bar and u_bar−1. Each factor of multiplicity m in the e-th power contributes its saving m−ceil(e m/3) against the degree of the underlying polynomial, times its degree. No full field-extension search is needed.

| d_3 | 13 | 14 | 15 | 16 | 17 | 18 |
|---|---:|---:|---:|---:|---:|---:|
| Count | 120 | 384 | 795 | 2421 | 4443 | 11493 |

Of the 120 rows passing this first screen, radical degrees 11,12,13 occur 24,45,51 times. The degree-11 difference screen leaves only the 24 radical-degree-11 cases. In these cases the negative leading digit of each individual nonintegral read is forced up to a scalar by the degree-13 cube-root divisor, and that of the difference is forced up to a scalar by the degree-11 radical. These are finite entry conditions for the next lifting calculation. The 27 cubical inner reductions and the triple outer residue branch have not been eliminated by this test.

```js
const mod=x=>((x%3)+3)%3;
const monic=(i,n)=>[...Array.from({length:n},(_,j)=>(Math.floor(i/3**j)%3)),1];
function divide(f,g){let r=f.slice(),q=Array(Math.max(0,f.length-g.length+1)).fill(0);
 for(let i=q.length-1;i>=0;i--){q[i]=r[i+g.length-1];if(q[i])for(let j=0;j<g.length;j++)r[i+j]=mod(r[i+j]-q[i]*g[j]);}
 return r.some(Boolean)?null:q;}
let I=[];
for(let d=1;d<=4;d++)for(let i=0;i<3**d;i++){
 const f=monic(i,d);if(!I.some(g=>g.length<=1+Math.floor(d/2)&&divide(f,g)))I.push(f);
}
function savings(f,e){let s=0,profile=[];
 for(const g of I){let m=0,gg=f,p;while((p=divide(gg,g))){gg=p;m++;}
  if(m>=2){s+=(g.length-1)*(m-Math.ceil(e*m/3));profile.push([g.length-1,m]);}
 }
 return [s,profile];}
let dist={},groups={};
for(let i=0;i<3**9;i++){
 const u=monic(i,9);if(u.every((x,j)=>j%3===0||x===0))continue;
 const v=u.slice();v[0]=mod(v[0]-1);
 const [x,H]=savings(u,2),[y,J]=savings(v,1),d=18-x-y;
 dist[d]=(dist[d]??0)+1;
 if(d<=13){const distinct=18-[...H,...J].reduce((z,[g,m])=>z+g*(m-1),0);const k=JSON.stringify([d,distinct]);groups[k]=(groups[k]??0)+1;}
}
const want={"13":120,"14":384,"15":795,"16":2421,"17":4443,"18":11493};
if(JSON.stringify(dist)!==JSON.stringify(want)||groups["[13,11]"]!==24||groups["[13,12]"]!==45||groups["[13,13]"]!==51)throw Error("census");
console.log({dist,groups});
```
