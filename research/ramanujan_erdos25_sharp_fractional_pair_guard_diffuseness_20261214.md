# Sharp finite diffuseness thresholds for pair guards: 1/4 and 1/5

**Proved.** On a finite positive weighted packet w with s=Σw_i≤1, cover every k-set by nonnegative fractional pair purchases, paying w_iw_j per unit on pair ij. For k=3 and k=4 the exact bill is e₂(w)/binom(k,2) whenever max w_i/s ≤ 1/(k+1). Both constants are sharp as universal caps, also for reciprocal-prime packets. Thus the triple threshold is exactly 1/4, closing the [gap left by the 1/6 construction](https://github.com/eliottcassidy2000/math/blob/d35d83967843e105ffbc3bfe966469d1318e2145/research/hardy_erdos25_triple_pair_fractional_one_sixth_20261214.md); quadruples have sharp threshold 1/5. These are finite guard prices, not density assertions for Erdős #25.

## Dual reduction: move mass until fractional coordinates form a negative clique

The constant fractional purchase 1/binom(k,2) is feasible. Equality holds as soon as the edge vector w_iw_j can be decomposed into nonnegative K_k incidence vectors, by the LP dual. Conversely, equality forces every pair's dual constraint to saturate by complementary slackness with that strictly positive purchase. A single-index guard can be expanded to all of its pair extensions at no greater cost, since s≤1, without compromising any covered k-set.

Normalize to x_i≥0, Σx_i=1, x_i≤1/m. The decomposition cone is closed and its dual consists of arrays c_ij with Σ_{ij⊂S}c_ij≥0 for each k-set S. For any such c minimize F(x)=Σ c_ij x_i x_j over the capped simplex, choosing among minimizers one with the fewest coordinates strictly between 0 and 1/m. If two such coordinates i,j have c_ij≥0, the one-variable curve replacing (x_i,x_j) by (x_i+t,x_j−t) is concave or affine (quadratic coefficient −c_ij). An allowed endpoint can only improve the minimum or preserve it with fewer fractional coordinates. This is impossible, so the fractional coordinates form a strict negative clique and there are at most k−1 of them. This is a capped, signed variant of the two-coordinate mass shift in [Motzkin–Straus](https://doi.org/10.4153/CJM-1965-053-6). If one wants to test a cap 1/m for pair guards at any k, it suffices to decompose edge products on supports of size at most m+k−2: the all-boundary case has m equal weights (and for k≥2 one includes that case explicitly). If all these minimizers have a decomposition, then no c separates any vector at that cap.

## Triples: complete the support on five vertices

Take m=4, k=3. There are either four saturated coordinates or three saturated and two fractional, so pad the support to five with zeros. Put E=Σ_{i<j}x_i x_j. For the triangle omitting i,j use price
```
Y_{V\{i,j}} = E/3 − (x_i+x_j)(1−x_i−x_j)/2.
```
It is nonnegative: Σx_i²≤1/4 gives E/3≥1/8, while t(1−t)/2≤1/8. To verify the marginal on ab, sum over the three omitted pairs in C=V\{a,b}. The formula is equivalent to E/3−(deg(i)+deg(j))/2+x_i x_j in the weighted complete graph. Its sum is E−Σ_{i∈C}deg(i)+E(C)=x_a x_b. Zero padding creates no artificial price: any triangle using a zero vertex must have zero price since it is incident to a pair of zero demand.

## Quadruples: buy the small-vertex subset first

Take m=5,k=4, rescale by 5, and call the h saturated coordinates heavy (weight 1). Either h=5 with no other positive weights (uniform decomposition), h=4 with at most three other weights summing to 1, or h=3 with three other weights summing to 2. Padding the small weights z₁,z₂,z₃ by zeros is harmless as before. Put U=Σz_i², S=Σz_i=5−h and set
```
T=(25−h−U)/12;   a_i=z_i(5−z_i)/3;   b_ij=z_i z_j.
```
We seek masses indexed by a small subset A⊂{1,2,3}, then distribute the mass uniformly over its 4−|A| heavy completions. The required small subset total mass is T, its one-index mass is a_i and its pair mass b_ij. If the first and second moments hold, the pair mass from i to the full heavy group is 3a_i−Σ_{j≠i}b_ij=h z_i, and the heavy-heavy total is forced by 6T=E. Symmetry then gives each individual heavy-containing edge marginal.

Write y for the mass at A={1,2,3}; every pair-only subset receives b_ij−y, every singleton receives a_i−Σ_{j≠i}b_ij+y, and the empty one gets T−Σa_i+Σb_ij−y. For h=4 choose y=0. Singletons have mass 2z_i(1+z_i)/3 and the empty set has (7−3U)/12≥0 since Σz_i=1. Every completion exists. For h=3 the empty subset cannot be completed; set y=(2−U)/4, its required value to make that mass zero. It is nonnegative since U≤2. If d_i=1−z_i, then Σd_i=1 and
```
y=(d_i d_j + d_l(d_i+d_j))/2 ≤ d_i d_j + d_l = z_i z_j
```
for the remaining small index l, so every pair-only mass is nonnegative. For each singleton the mass is z_i(2z_i−1)/3+y. At fixed z_i the other squares total at most 1+(1−z_i)², by their sum and cap. Thus y≥z_i(1−z_i)/2, making the singleton mass at least z_i(z_i+1)/6. This gives all nonnegative K₄ prices. The rescaling of edge weights is homogeneous.

## Why neither cap can increase

Take k+1 distinct near-equal weights. Each K_k omits precisely one vertex, so any decomposition forces pair demands to have the additive shape A−u_i−u_j. In particular on any four indices the two opposite-pair sums would agree. For the prescribed product weights the difference, for example, is (w_i−w_l)(w_j−w_k), nonzero for distinct weights. Distinct reciprocals of k+1 primes in [Y,(1+ε)Y] give the same obstruction, with s≤1 for large Y; the prime number theorem gives such packets for every fixed ε>0 as Y increases. Hence no cap greater than 1/(k+1) is universal for k=3 or 4.

## Archive and exact replay

The [older tournament entropy pentagon](https://github.com/eliottcassidy2000/math/blob/43d3d593f7e021418d926a23b28661370d670834/05-knowledge/results/tournament_code10_weighted_entropy_selects_pentagon_vertices_20261210.md) shows a different quadratic extremization in which distributed populations move to endpoint profiles. Here endpoint reduction is an exact dual feasibility argument, not an entropy statement or a theorem about tournaments. The mass shift gives a concrete next test for k=5: examine at most eight active coordinates at the candidate cap 1/6, keeping the complete negative-clique restriction on fractional dual coordinates.

The integer replay verifies 1,187,540 triangle pair marginals and 5,848 quadruple small-bank assignments with all their heavy marginals.

```js
let triangular=0,tetra=0;
const E=x=>x.reduce((s,a,i)=>s+x.slice(i+1).reduce((t,b)=>t+a*b,0),0);
for(let Q=1;Q<=24;Q++){
 for(let a=0;a<=Q;a++)for(let b=0;b<=Q;b++)for(let c=0;c<=Q;c++)for(let d=0;d<=Q;d++){
  const e=4*Q-a-b-c-d;if(e<0||e>Q)continue;
  const w=[a,b,c,d,e], total=E(w),Y=[];
  for(let i=0;i<5;i++){Y[i]=[];for(let j=i+1;j<5;j++){
   const t=2*total-3*(w[i]+w[j])*(4*Q-w[i]-w[j]);if(t<0)throw Error('negative');Y[i][j]=t;
  }}
  for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
   let s=0;for(let u=0;u<5;u++)for(let v=u+1;v<5;v++)if(![u,v].includes(i)&&![u,v].includes(j))s+=Y[u][v];
   if(s!==6*w[i]*w[j])throw Error('triangle');triangular++;
  }
 }
 for(let h=3;h<=4;h++)for(let a=0;a<=Q;a++)for(let b=0;b<=Q;b++){
  const c=(5-h)*Q-a-b;if(c<0||c>Q)continue;const z=[a,b,c],U=z.reduce((s,x)=>s+x*x,0);
  const total= (25-h)*Q*Q-U; // T, scaled by 12
  const t=h===3?3*(2*Q*Q-U):0;const M=Array(8).fill(0);M[7]=t;
  for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)M[(1<<i)|(1<<j)]=12*z[i]*z[j]-t;
  for(let i=0;i<3;i++)M[1<<i]=4*z[i]*(5*Q-z[i])-12*z[i]*((5-h)*Q-z[i])+t;
  M[0]=total-M.reduce((s,x)=>s+x,0);
  if(h===3&&M[0]!==0)throw Error('zero');if(M.some(x=>x<0))throw Error('tetra positivity');
  for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)if(M[(1<<i)|(1<<j)]+M[7]!==12*z[i]*z[j])throw Error('tetra pair');
  for(let i=0;i<3;i++){
   let heavy=0;for(let b=1;b<8;b++)if((b>>i)&1)heavy+=M[b]*(4-b.toString(2).replace(/0/g,'').length);
   if(heavy!==12*h*Q*z[i])throw Error('cross');
  }
  const hh=M.reduce((s,v,b)=>{const x=4-b.toString(2).replace(/0/g,'').length;return s+v*x*(x-1)/2},0);
  if(hh!==6*h*(h-1)*Q*Q)throw Error('heavy');tetra++;
 }
}console.log({triangular,tetra});
```
