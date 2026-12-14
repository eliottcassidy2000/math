# The sharp one-sixth cap for fractional pair guards on five-prime rows

**PROVED, with one finite exact cone check.** For pair guards covering all five-sets, the fractional bill is e₂(w)/10 whenever max w_i≤Σw_i/6. The cap is sharp, including for reciprocal weights of distinct primes. This extends the [quarter-cap separator](https://github.com/eliottcassidy2000/abstract-structures/commit/0df6574361ba43010d9e0e07b89227d64630f661) and the [sharp one-fifth theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/23a00cf58e7e987eed70a1f4d3b6f46e565b42c4); the [general obstruction](https://github.com/eliottcassidy2000/math/commit/bc6bb5ca0b282af58510508fb434f2bc5c25f469) supplies the upper barrier. This is a fractional finite certificate, not an integral price or a solution to [Erdős #25](https://www.erdosproblems.com/25).

Work in the dual: seek nonnegative clique weights on 5-sets whose pair marginals are w_i w_j. Summing all pair equations gives a price e₂(w)/10, which matches the uniform purchase 1/10 on every pair. The argument works in the pair-only model at any scale. If the original packet has total reciprocal weight at most one, singleton guards may be replaced by all their containing pairs without raising cost. For the cone test rescale to total 6 and cap one. For any pair-table separator with nonnegative sum on every 5-clique, a minimum of its homogeneous quadratic on the capped simplex occurs with at most four unsaturated coordinates: each free pair has nonpositive coefficient by two-sided mass transfer at a minimum; five free coordinates force all those coefficients to vanish, and then one can transfer to a boundary at the same value, reducing the number of free coordinates. Thus it suffices to handle at least three saturated weights.

## Two reusable boundary constructions for general k

For k-clique generators and total k+1, cap one, suppose there are at most k+2 positive weights. Pad to n=k+2 with zeros. Price each k-set by the pair {i,j} it omits:
```
H = e₂(w)/binom(k,2),  M_i = w_i(k+1−w_i)/(k−1),
h_ij = H−M_i−M_j+w_i w_j.
```
Indeed Σ M_i=kH; the total price is H and the price of omitted pairs incident with i is H−M_i, so the retained pair has price exactly w_i w_j. Writing x=1−w_i and y=1−w_j gives h_ij=H−(k+1)/(k−1)+xy+(x²+y²)/(k−1), nonnegative because Σw_i²≤k+1. Since all prices are nonnegative, zero vertices never occur in a positively priced clique.

If instead there are k saturated vertices and the residuals a_i sum to one (k≥4), use only cliques with up to two residuals. Give each clique with residuals a,b price Z_ab=ab/binom(k,2), and each clique with just residual a price Y_a=[a−(k−2)a(1−a)/k]/(k−1). Give the all-unit clique the unused mass at any unit pair. The residual–residual and unit–residual demands saturate by counting choices of units. Writing Q=Σa_i², the used unit–unit mass is (k−2)[(k+1)+(k−1)Q]/[2k(k−1)]≤(k−2)/(k−1). If all k+1 positive weights are units, use all cliques uniformly.

For k=5 these cases leave only four saturated vertices and four residuals a_i∈[0,1] with Σ a_i=2. The four-residual face is the only place the finite check below is needed.

## Exact cone certificate on the four-residual face

Do not use cliques with all four residuals. Price each 5-clique containing triple of residuals omitting residual i by λ_i/6 (two unit vertices). Write E=Σ_{i<j} a_i a_j and R=3(E−1)/5. Choose λ_i summing to R. For two residuals a_i,a_j and three units, use price (a_i a_j−R+λ_i+λ_j)/4. For one residual a_i and four units, use price a_i(3a_i−2)/4+R−λ_i. These formulas saturate the two types of pair involving residuals by direct summation. The unit–unit marginal is 2−E+5R/3=1. Nonnegativity amounts precisely to
```
λ_i≥0;  λ_i≤R+a_i(3a_i−2)/4;
λ_i+λ_j≤a_k a_l   when {i,j,k,l}={1,2,3,4}.
```
The last form uses the prescribed sum to complement the lower bounds from the two-residual prices.

Eliminate λ_4 using the sum constraint, leaving 14 rows in three unknowns. By Farkas' lemma feasibility requires all nonnegative linear cancellations of these rows to have nonnegative weighted right-hand side. It suffices to check minimal positive cancellations: their supports have size at most four, and every ray can be recovered by minors of a full-rank choice of columns. The replay below enumerates the 41 rays and checks all four tetrahedra of the residual octahedron (join its diagonal 1100↔0011 to each edge of the equatorial four-cycle). A quadratic is nonnegative on a tetrahedron if its degree-two Bernstein coefficients in barycentric coordinates are all nonnegative. Vertices and pair midpoints give those coefficients exactly. The only negative coefficient type comes from the ray that adds two complementary pair bounds. All such rays are nonnegative analytically: if x=a_i a_j+a_k a_l then E=x+(a_i+a_j)(a_k+a_l)≤x+1, so R≤3x/5≤x. This finite check uses integer arithmetic throughout, not a grid or a floating LP.

**Sharpness.** On six positive vertices a 5-set omits one vertex, so each saturated pair demand would have form H−h_i−h_j. This forces all three opposite-pair sums within any four fixed vertices to match. Products of four distinct weights do not, since a difference of such sums is the product of two nonzero weight differences. Six distinct sufficiently close primes exist in every fixed relative interval at large enough scale by the prime number theorem; their reciprocal weights make the maximum fraction arbitrarily close to 1/6 from above.

## Exact replay (Node.js)

Right sides use scale 20D² at input a_i=w_i/D. At a midpoint the denominator is 2, and subtracting the two endpoint bills from the scaled midpoint bill gives twice the Bernstein coefficient in endpoint scale. An exception is accepted only for the analytic complementary bound.

```js
function comb(n,k){let o=[];function f(a,j){if(a.length===k){o.push(a);return;}for(let i=j;i<n;i++)f(a.concat(i),i+1);}f([],0);return o;}
function det(A){if(!A.length)return 1;return A[0].reduce((s,z,j)=>s+(-1)**j*z*det(A.slice(1).map(a=>a.filter((_,k)=>k!==j))),0);}
const rows=[];
function add(a,b){rows.push({v:a.slice(0,3).map(x=>x-a[3]),b:(w,D,R)=>b(w,D,R)-a[3]*R});}
for(let i=0;i<4;i++){
 const e=Array.from({length:4},(_,j)=>+(i===j));
 add(e,(w,D,R)=>R+5*w[i]*(3*w[i]-2*D));
 add(e.map(x=>-x),()=>0);
}
for(const [i,j] of comb(4,2)){
 const other=[0,1,2,3].filter(k=>k!==i&&k!==j),e=Array.from({length:4},(_,k)=>+(k===i||k===j));
 add(e,w=>20*w[other[0]]*w[other[1]]);
}
const rays=[];
for(let s=1;s<=4;s++)for(const I of comb(rows.length,s)){
 const A=I.map(i=>rows[i].v);let C;
 for(const J of comb(3,s-1)){
   const c=A.map((_,i)=>i%2===0?det(A.filter((_,j)=>j!==i).map(a=>J.map(j=>a[j]))):-det(A.filter((_,j)=>j!==i).map(a=>J.map(j=>a[j]))));
   if(c.some(x=>x!==0)){C=c;break;}
 }
 if(!C||C.some(x=>x===0)||C.some(x=>x*C[0]<0)||[0,1,2].some(j=>A.reduce((s,a,i)=>s+a[j]*C[i],0)!==0))continue;
 rays.push(I.map((i,j)=>[i,Math.abs(C[j])]));
}
const O=[1,1,0,0],P=[0,0,1,1],Q=[[1,0,1,0],[1,0,0,1],[0,1,0,1],[0,1,1,0]];
function bill(c,w,D){const e=comb(4,2).reduce((s,[i,j])=>s+w[i]*w[j],0),R=12*(e-D*D);return c.reduce((s,[i,m])=>s+m*rows[i].b(w,D,R),0);}
let bad=[],min=0;
for(const c of rays)for(let j=0;j<4;j++){
 const V=[O,P,Q[j],Q[(j+1)%4]],diag=V.map(v=>bill(c,v,1));
 for(let i=0;i<4;i++)for(let h=i;h<4;h++){
  const m=V[i].map((x,j)=>x+V[h][j]);
  const x=bill(c,m,2)-diag[i]-diag[h]; // twice the Bernstein coefficient
  if(x<0){
   // Analytic exception: two complementary pair upper bounds.
   const ends=c.map(([p,z])=>[rows[p].v,z]); 
   if(c.length!==2 || c.some(([p,z])=>p<8||z!==1) ||
      ends[0][0].some((z,k)=>z+ends[1][0][k]!==0))throw Error(JSON.stringify([c,j,i,h,x]));
   bad.push([c,j,i,h,x]);
  }
 }
}
if(rays.length!==41||bad.length!==4)throw Error("certificate counts");
console.log(rays.length,bad.length);
```
