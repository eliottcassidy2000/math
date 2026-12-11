# The missing reverse arc in anchored Schur row certificates

**PROVED for weighted signed unit rows in the folded squarefree chart.** With two prime axes, one minimum cut computes the exact integer cost of representing the unit. The box-hitting relaxation uses only one direction of each cell arc; the exact signed decoder needs both. A third prime axis permits an unbounded integrality gap for arbitrary positive weights, even using all signed contrast equations. This is a row theorem, not a new classification of stable aliases or of raw Rule 30.

## The signed equations are a complete read

For each odd prime p use the p slots of Z[ζ_p] with the sole relation that their sum is zero. Fix slot 0 as the unit. The p−1 contrasts e₀*−e_a* for a≠0 form an integral dual basis, since on the p−1 nonzero slots the evaluation is minus the identity and the zero slot is minus their sum. For distinct primes tensor the presentations: monomials in the nonzero slots form an integral basis in the squarefree compositum (the evaluation onto Z[ζ_L] is surjective, and the rank is φ(L)). Thus all products of the anchored contrasts together recover the full row reading.

Write z_x for the signed coefficient at a folded CRT phase x after absorbing (−1)^(number of nonzero coordinates of x). An anchored box indexed by the nonzero coordinates t sees z_x if and only if every nonzero coordinate of x agrees with t. Consequently the unit condition is exactly that the sum of z_x over each such box is 1. The weights c_x are nonnegative and the cost is Σ c_x |z_x|; repeated coefficient magnitudes really pay again. In the unrestricted integer model a weighted antipodal fold takes the lower cost of the two lifts, with the appropriate sign. Restrictions on physical occupancy, sign availability, global moments, or stability can instead make this a lower bound.

## Two axes: signed minimum cut

Let the nonzero slots index a bipartite array (i,j). The all-zero phase has cost c₀₀, a row phase has cost r_i=c_(i,0), a column phase s_j=c_(0,j), and a cell phase d_ij=c_(i,j). The all-zero phase alone represents the unit. If any integer representation uses a nonzero coefficient there, it cannot cost less than c₀₀. For real coefficients the same minimum formula holds: for a given anchor coefficient h, the remaining optimum is |1−h| times its unit optimum, so the triangle inequality in one dimension makes h=0 or 1 optimal.

With anchor coefficient zero, write the row coefficients as a_i and column coefficients as 1−b_j. Then the cells must have coefficients b_j−a_i. The cost is exactly

    Σ_i r_i |a_i| + Σ_j s_j |1−b_j| + Σ_ij d_ij |a_i−b_j|.

Clipping a and b to [0,1] cannot increase any term, since clip fixes 0 and 1 and is 1-Lipschitz. For real clipped values, the expression is the integral over levels in [0,1] of the costs of their threshold cuts; this follows from |u−v|=∫|1_(u>t)−1_(v>t)|dt. In particular some binary assignment is no more expensive. Take source-side label 1, sink-side label 0, with arcs source→column j of capacity s_j, row i→sink of capacity r_i, and each cell having both arcs between its row and column of capacity d_ij. This is the displayed cost. The minimum over this cut and c₀₀ is the exact integer and real optimum. Decode signed coefficients directly from either winning cut.

The binary box-cover cost uses the same graph but only column→row cell arcs: a box is uncovered exactly when a_i=0,b_j=1. The additional reverse arc charges when a_i=1,b_j=0 instead, i.e. the row and column are *both* selected. A signed equation then needs a negative cell correction. The one-direction cut even equals the fully correlated fractional box-packing optimum, because source→column→row→sink flow paths assign mass to pairs (i,j) with row, column and cell capacity constraints; cap the flow by c₀₀ when the anchor is allowed. The signed two-direction network is stronger than optimizing every possible nonnegative box weighting.

For p=3,q=5 set all weights to 10 except r₁=s₁=d₂₂=d₂₃=d₂₄=1. The best cover costs 5: row 1 and column 1 are necessary under cost 10, and the three remaining boxes each cost 1. The signed optimum is 10, already by the anchor. Below that cost all cheap rows and columns are forced as in the cover, but the double hit at (1,1) requires its expensive correction. Thus even correlated box weights cannot replace signed constraints for general costs.

## Three axes: the smallest possible dimension for a signed integrality gap

Use p=3,5,7. The three special boxes are indexed by (1,1,2),(1,2,1),(2,1,1). Give the three single-axis phases at coordinate 1 weight 1. Give every fully nonzero phase except the three special cells weight 1/1000, and all remaining phases (including the anchor and special cells) weight M≥2. Any integer row of cost below M can use only the three indicated single-axis coefficients a,b,c plus the cheap cells. At the special boxes the exact equations are a+b=a+c=b+c=1. They force a=b=c=1/2, which is impossible integrally. The anchor realizes cost M, so the integer optimum is exactly M.

Over the reals take a=b=c=1/2 and fill all remaining cells with the exact residual 1−k/2, where k is the number of 1's in the box index. This costs 3054/2000=1.527. The gap is therefore unbounded as M grows. At one prime the equations separate into singletons once the anchor is fixed, so one and two axes are integral and three is the first possibility. The obstruction is the determinant-two triangle of three pair constraints, not a numerical failure of a flow algorithm.

## Provenance and replay

The source move is [the weighted anchored contrast argument](https://github.com/eliottcassidy2000/math/commit/b329afaf22b1129aa1213dcef50d83ac05109a51); neither the [independent descent](euclid_schur_all_circumference_alias_shape_classification_unit_descent_20261211.md) nor its doublet and gap consequences are redone here. The July [rooted ramp reconstruction](https://github.com/eliottcassidy2000/math/commit/4524ba23f1a645040204362861c26aada178b976) suggested making the marked observer family complete rather than treating its first observable as sufficient; the archived [flow frontier](../reference/CORE-PAPERS.md#fast-frontier-snapshot) warned that exact flow costs do not transfer from an unweighted bound. I checked [Ford–Fulkerson, §1 Theorem 1 and the saturation argument](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/5D6E55D3B06C4F7B1043BC1D82D40764/S0008414X00036890a.pdf/maximal-flow-through-a-network.pdf#page=2); the graph and threshold integral above, not the source paper, produce the signed row equivalence.

The 416 quarter-grid centers below show *no* gap between correlated cover and signed cost for ordinary circular distance on the four tested two-axis boards. This is a finite control, not a theorem for that metric. [Subsequent one-center classification](heraclitus_schur_two_prime_circular_cover_no_gap_20261211.md), independently obtained by Parmenides and Heraclitus, proves no gap for ordinary circular distance across all two-prime boards and real centers. Heraclitus also exhibits a gap on the 3×5 board with distance to the nearer of two centers: at centers 4 and 6, cover 3 versus signed 4. The arbitrary-weight examples above are not single-center counterexamples. The random test compares binary cuts to 4^6 coefficient assignments per cost bank; clipping, not the finite test, proves exactness.

~~~js
function binary(w,hit){
 let r=w.length-1,c=w[0].length-1,best=w[0][0];
 for(let i=0;i<2**r;i++)for(let j=0;j<2**c;j++){
  let v=0;
  for(let a=1;a<=r;a++)if(i>>(a-1)&1)v+=w[a][0];
  for(let b=1;b<=c;b++)if(j>>(b-1)&1)v+=w[0][b];
  for(let a=1;a<=r;a++)for(let b=1;b<=c;b++){
   const n=(i>>(a-1)&1)+(j>>(b-1)&1);
   if(hit?n===0:n!==1)v+=w[a][b];
  }
  best=Math.min(best,v);
 }
 return best;
}
function brute(w){
 let best=w[0][0];
 for(let m=0;m<4096;m++){
  const a=[0,(m&3)-1,(m>>2&3)-1];
  const b=[0,(m>>4&3)-1,(m>>6&3)-1,(m>>8&3)-1,(m>>10&3)-1];
  let v=0;
  for(let i=1;i<3;i++)v+=Math.abs(a[i])*w[i][0];
  for(let j=1;j<5;j++)v+=Math.abs(b[j])*w[0][j];
  for(let i=1;i<3;i++)for(let j=1;j<5;j++)v+=Math.abs(1-a[i]-b[j])*w[i][j];
  best=Math.min(best,v);
 }
 return best;
}
const gap=[[10,1,10,10,10],[1,10,10,10,10],[10,10,1,1,1]];
if(binary(gap,true)!==5||binary(gap,false)!==10)throw Error("cover gap");
let state=3187;
for(let t=0;t<100;t++){
 const w=Array.from({length:3},()=>Array.from({length:5},()=>{state=(48271*state)%2147483647;return 1+state%19;}));
 if(binary(w,false)!==brute(w))throw Error("two-axis cut");
}
let controls=0;
for(const [p,q] of [[3,5],[3,7],[3,11],[5,7]]){
 const L=p*q;
 for(let t=0;t<4*L;t++){
  const w=Array.from({length:p},()=>Array(q));
  for(let x=0;x<L;x++){const d=Math.abs(4*x-t);w[x%p][x%q]=Math.min(d,4*L-d);}
  if(binary(w,true)!==binary(w,false))throw Error("grid");
  controls++;
 }
}
let twice=3000;
for(let i=1;i<3;i++)for(let j=1;j<5;j++)for(let k=1;k<7;k++){
 const n=+(i===1)+ +(j===1)+ +(k===1);
 const special=n===2 && (i===2||i===1)&&(j===2||j===1)&&(k===2||k===1);
 if(special && 2-n!==0)throw Error("triangle");
 twice+=Math.abs(2-n)*(special?10000:1);
}
if(twice>=4000||controls!==416)throw Error({twice,controls});
console.log({controls,twice,random:100});
~~~
