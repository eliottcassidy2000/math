# Erdős #600: a collision polynomial for exact adjacent-cap cloning

For a graph G on m vertices, let W_e be the original common neighbors of edge e. Suppose 1≤|W_e|≤b. To add exactly k vertices by cloning, choose tentative clone weights z∈[0,1]^m with sum k. For new cap b+r, r≥1, put
```
h_e = b+r+1−|W_e|,
P(z) = Σ_(e∈E) Σ_(S⊂W_e, |S|=h_e) ∏_(v∈S) z_v,
H(z) = Σ_(uv∈E) (1+z_u)(1+z_v) − 4(1+2b) P(z).
```
The inner sum is empty if h_e>|W_e|. Then
```
F_(b+r)(m+k) ≥ max_(z∈[0,1]^m, Σz=k) H(z) − (b+2)/8.
```
In fact the discrete maximum of H differs from the continuous maximum by at most (b+2)/8. The result is a graph-specific, nonuniform extension of [adjacent-cap uniform cloning](https://github.com/eliottcassidy2000/math/blob/1c2e78d696d1c06fb73622f6d9de813aa642df1f/research/erdos600_every_adjacent_cap_near_quadratic_gap_subscale_cloning_20261214.md) and [higher-order collision accounting](https://github.com/eliottcassidy2000/math/blob/1cc5e8282a947ef565d530035a1eda618f788208/research/erdos600_wider_cap_clone_collision_exponent_and_windows.md). It does not prove eventual divergence in [Erdős #600(i)](https://conjectures.io/problems/erdos600-erdos-600-parts-i).

## 1. Physical interpretation at integral clone weights

Duplicate the vertices with z_v=1, in independent fibers. An old edge e is bad if its new page count exceeds b+r. This is precisely the condition that its selected witnesses contain an h_e-subset, so the number of bad edges is at most P(z). Keep the union of blowups of old triangles that contain no bad edge. Every retained edge is covered; its base edge is not bad and its page count can only have decreased from the intact blowup. Any omitted base edge block belongs to some triangle containing a bad edge. Each bad edge can charge its own block and at most 2b others. Each block costs at most four edges. This proves that the trimmed graph on exactly m+k vertices has at least H(z) edges. It is a lower bound, not an equality for the graph's actual edit cost.

## 2. One rounding move works at every collision degree

The move is a cardinality-preserving pair exchange in the sense of [Ageev–Sviridenko pipage rounding](https://research.ibm.com/publications/pipage-rounding-a-new-method-of-constructing-algorithms-with-proven-performance-guarantee). Hold all but two fractional coordinates fixed. The coefficient of z_i z_j in H is at most 1 if ij is an edge, and at most 0 otherwise: collision monomials are squarefree and have nonpositive coefficients. Along the line (z_i+s,z_j−s) this gives a convex function for a nonedge. Thus round along nonedges without decreasing H until the fractional vertices form a clique, of size ≤b+2.

For a remaining pair, randomize between the two endpoints of its feasible segment to keep mean displacement zero. If the pair coefficient in H is c≤1, the expected objective change is −c E[s²]≥−E[s²]. The potential V(z)=Σ z_i(1−z_i)/2 has expected change exactly −E[s²]. Instead of randomizing, take the endpoint with no decrease in H−V. One coordinate becomes integral at each move, and the integral constraint precludes a single fractional vertex at the end. The potential at the start of this second phase was at most (b+2)/8, and at the end it is zero. In the first-cap triangle case one can sharpen the loss to 1/3.

There is a stronger structural read at an actual continuous maximizer: choose one with the fewest fractional vertices. Each fractional pair must have **strictly positive net mixed coefficient** at that maximizer, not merely be adjacent. Otherwise the same convex exchange gives an endpoint without loss. Thus the remaining clique is in the graph of profitable pair interactions *after* subtracting joint witness costs. Large overlap can help the rounding by making a pair convex; it is a cost only for finding a strong fractional starting vector.

## 3. An adjacent-cap degree alternative

Let D=Σ_v |deg(v)−2e/m|, p=k/m≤1/2 and e=|E(G)|>0. Set S={v:deg(v)>2e/m}, s=|S|/m, and z_v=p+p(1_S(v)−s). Each tentative clone weight lies between 0 and 2p. The degree pressure is Δ=Σ_(v∈S)deg(v)−2es=D/2. Expanding the intact score gives
```
Q(1+z)−(1+p)²e = p(1+p−ps)Δ + p²(e(S)−s²e) ≥ pD/2−p²e.
```
Every collision monomial for the adjacent cap has degree at least two. Since z_v≤2p≤1 and at most 2^b monomials occur per edge, the theorem yields
```
F_(b+1)(m+k) ≥ (1+p)²e + pD/2 − K_b e p² − (b+2)/8,
K_b = 1 + 16(1+2b)·2^b.
```
No regularity assumption was used; the penalty can instead be evaluated on the actual signed profile. Taking k closest to mD/(4K_b e) gives an order with gain at least D²/(16K_b e)−K_b e/(4m²)−(b+2)/8 above the normalized parental score. If G is an extremizer with D≫√e, this yields a diverging surplus over that score. The same-order extremal gap is at least this surplus only if the normalized cap-b optimum does not increase too much by the selected order. Regular extremizers have D=0 and require a distinct argument.

For b+r≥2b the collision polynomial is zero. Consequently the [positive discrepancy transfer](https://github.com/eliottcassidy2000/math/blob/be646a5ef57db679ec82a7ccd125dba02025731f/research/erdos600_partial_blowup_positive_discrepancy_superlinear_correction_20261214.md), [Janzer–Tomon–Yip's discrepancy bound](https://arxiv.org/html/2609.37961v2) and the usual fixed-cap upper/lower density estimates give the m^(4/3−o(1)) interior bonus for every fixed b→2b. This observation does not transfer it to each adjacent step between b and 2b.

## Archive connections used

- [July resultant corner jets](https://github.com/eliottcassidy2000/math/blob/310a26d1be7e3458bfe19f40b770161664b0baef/01-canon/theorems/THM-3028-eighth-resultant-jet-and-corner-constant-closed-forms.md): the sign and coefficient of a specific mixed term matter, even if degree counts agree. Here reading the mixed coefficient along a pair determines the rounding direction; global collision counts are too coarse.
- [July physical blind-necklace obstruction](https://github.com/eliottcassidy2000/math/blob/d793abd37521455c08273aaec0e4f4e99c6f4a73/01-canon/theorems/THM-2561-positive-interval-physical-six-comb-blind-necklace-hostile.md): target-resolved incidence finds actual failures a generic fixed selector misses. Here the relevant selected subset is indexed by the actual witness set W_e, not by clone proportion alone.
- [December Pollock/Fermat elliptic correlation](https://github.com/eliottcassidy2000/math/blob/4695920c997a432a049ba927f980276b6e68e40d/05-knowledge/results/fermat_gap_pollock_elliptic_correlation_weil_20261210.md): single-site counts do not recover joint occurrence, and coincident branches need separate terms. Here keeping joint witness monomials fixes the analogous loss; elliptic point counting itself does not transfer.

## Exact replay

Through order six, 6,312 nonempty labeled graphs with every edge covered; 512,205 comparisons of a half-integral vector to the best integral penalized objective at the same clone count. The exhaustive replay uses the common bound 4(1+2b) and verifies the rounding inequality, not asymptotic graph extremality.

```js
let graphs=0,checks=0, sharp=0;
for(let m=3;m<=6;m++){
 const E=[];for(let u=0;u<m;u++)for(let v=u+1;v<m;v++)E.push([u,v]);
 for(let h=1;h<1<<E.length;h++){
  const A=Array.from({length:m},()=>Array(m).fill(false)), es=E.filter((_,i)=>h>>i&1);
  for(const [u,v] of es)A[u][v]=A[v][u]=true;
  const W=es.map(([u,v])=>Array.from({length:m},(_,w)=>w).filter(w=>A[u][w]&&A[v][w]));
  if(W.some(ws=>!ws.length))continue;
  const b=Math.max(...W.map(ws=>ws.length));
  graphs++;
  for(let r=1;r<=b;r++){
   const C=4*(1+2*b), best=Array(m+1).fill(-Infinity);
   const prod=(z,ws,h)=>h===0?1:ws.reduce((s,w,i)=>s+z[w]*prod(z,ws.slice(i+1),h-1),0);
   const objective=z=>es.reduce((s,[u,v],i)=>s+(1+z[u])*(1+z[v])-C*prod(z,W[i],b+r+1-W[i].length),0);
   for(let h=0;h<1<<m;h++){
    const z=Array.from({length:m},(_,i)=>h>>i&1),k=z.reduce((s,v)=>s+v,0);
    best[k]=Math.max(best[k],objective(z));
   }
   for(let h=1;h<1<<m;h++){
    const z=Array.from({length:m},(_,i)=>(h>>i&1)/2), k=z.reduce((s,v)=>s+v,0);
    if(k%1)continue;
    checks++;
    if(8*(objective(z)-best[k])>b+2)throw Error([m,b,r,k]);
   }
  }
 }
}
console.log({graphs,checks});
```
