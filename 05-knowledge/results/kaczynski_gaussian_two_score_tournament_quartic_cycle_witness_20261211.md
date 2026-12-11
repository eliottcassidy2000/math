# A six-vertex two-score fiber separates at quartic Gaussian order

2026-12-11. A concrete continuation of the [cubic-invisible score-fiber classification](kaczynski_gaussian_cubic_score_fiber_exact_area_classification_20261211.md). One triangle reversal preserves the score vector and is invisible to all three preceding orders, yet has a nonzero quartic probability difference. Thus the two-score criterion is not an all-order symmetry.

Order the 15 unordered edges of K6 lexicographically with bit 0 first, and let a bit 1 orient its pair from its smaller to its larger label. Take orientation F at mask 284 and F' at mask 345. Both have the labeled outdegrees (2,3,3,3,2,2), and F' is obtained by reversing only the 0,1,3 triangle. The masks differ precisely at bits 0,2,6. Let a=2/π and let P_F be the Gaussian circulation probability of the prescribed motif in an ambient n-vertex tournament. Then
```
log P_F' − log P_F = −8 a²(1−2a)²/(n−2)^4 + O(n^(-5)).
```
For disjoint copies filling n vertices, n divisible by six, cross-copy Gaussian edge covariances vanish, hence the log difference is −(4/3)a²(1−2a)²/n³+O(n^(-4)). The witness uses six vertices; a strong tournament on at most five vertices with at most two scores is unique at each such order up to isomorphism (at five it must be regular, and the regular five-vertex tournament is unique).

## Exact finite coefficient rule

For the fixed motif, set z=1/(n−2) and normalized covariance I+zC. The entry C_ij for distinct prescribed arcs is minus the inner product of their signed incidence columns; its value is ±1 for meeting edges and zero otherwise. Define R_F(z)=2^15 P_F. Repeated Gaussian differentiation gives the degree-r coefficient of R_F as the sum over multisets of r off-diagonal coordinate pairs:
```
sum_(multi-index m with total r) [ product C_ij^(m_ij)/m_ij! ]
                                  · product_i E He_(deg_i)(|G|).
```
Indeed the covariance derivative acts on the density by sum_(i<j) C_ij ∂_i ∂_j. At z=0 the derivatives factor and all their signs multiply to +1. Integrating on the positive orthant gives the displayed half-normal Hermite moments. Near z=0 the covariance stays uniformly positive definite for this fixed motif; all fixed derivatives are dominated by polynomial times a Gaussian, so the finite expansion has the usual next-order remainder. The moments at positive even orders vanish, at order one equal sqrt(a), and at order three equal −sqrt(a). At degree four every contributing nonzero support has only degrees one and three.

The resulting fourth coefficients are exact:
```
mask       [a²]   [a³]   [a⁴]
 284        104    272    232
 345         96    304    200
difference   −8     32    −32
```
They can be computed by the short replay below. The constant term of R_F is one and all terms through cubic match by the score classification and the fixed divergence ledger. Thus their quartic difference also equals the difference of log coefficients.

## Exact replay

```js
const E=[];
for(let u=0;u<6;u++) for(let v=u+1;v<6;v++) E.push([u,v]);
function tally(mask){
  const D=E.map(([u,v],i)=>((mask>>i)&1)?[u,v]:[v,u]);
  const P=[];
  for(let i=0;i<D.length;i++) for(let j=i+1;j<D.length;j++){
    let s=0;
    for(let u=0;u<2;u++) for(let v=0;v<2;v++)
      if(D[i][u]===D[j][v]) s+=(u===v?-1:1);
    if(s) P.push([i,j,s]);
  }
  const d=Array(15).fill(0), c=Array(5).fill(0);
  function visit(from,r,w,last,times){
    if(r===4){
      let k=0;
      for(const x of d) if(x){
        if(!(x&1))return;
        if(x===3)w=-w;
        k++;
      }
      c[k/2]+=w;
      return;
    }
    for(let j=from;j<P.length;j++){
      const [u,v,s]=P[j], f=j===last?times+1:1;
      d[u]++;d[v]++;
      visit(j,r+1,w*s/f,j,f);
      d[u]--;d[v]--;
    }
  }
  visit(0,0,24,-1,0);
  return c.map(x=>x/24);
}
if(String(tally(284))!=="0,0,104,272,232") throw Error("284");
if(String(tally(345))!=="0,0,96,304,200") throw Error("345");
```
The weights are scaled by 4! until the end, so each division is exact in the replay. This retains sign interactions one order beyond the scalar imbalance and planar cubic area tests.
