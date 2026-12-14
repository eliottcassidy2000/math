# Sharp marked-entry budgets for binary registered spectra modulo two

Use the [complete size-prime fiber classification](https://github.com/eliottcassidy2000/math/commit/64fec9cd84ff0d9239101f8e3ce9d8e68b854de3) over F₂ on even-order binary matrices. This is a different observation model from exact integer spectra and from [their repair budgets](https://github.com/eliottcassidy2000/math/commit/c0a6cf6d95e5967c6fd4a59298548d0b94129ae7). Here all characteristic-polynomial coefficients are reduced modulo two, but queried entries are literal binary cells.

| Promised class | Minimum fixed marks | Minimum worst-case adaptive marks |
|---|---:|---:|
| Both margins nonconstant | n | 1 |
| All binary boards | 2n−2 | 2n−2 |

On the first class every fiber is a pair. In a fair random even-order board both margins vary with exact probability 1−2^(2−n)+2^(3−2n), so the one-bit adaptive case is typical. The exact-integer model instead has very rare twins. The difference is modular loss, not measurement noise within the same model.

## Which additive differences can a marked set hide?

Equal registered spectra imply equal traces, so the difference of two boards is an additive board Δ_ij=a_i+b_j. Equal trace at the identity requires sum(a)=sum(b) in F₂. Conversely **every nonzero additive difference with this parity restriction is hidden by some full modular spectral fiber**:

- If both a,b vary, put σ=sum(a), choose A with row margin a and column margin b+σ·1. These margins have equal totals because n is even, and can be realized by filling an (n−1)-square first and solving the last row and column. The unipotent conjugate A+AJ+JA+σJ differs from A by exactly Δ. Both margins vary.
- If one side is constant, Δ reduces to a single rank-one term u w or e v with zero trace. Take A=0. Every registered translate of Δ has square zero, so it has the same bank as zero. This includes the all-ones difference J.

Regard the marked cells as edges of a bipartite graph on row labels and column labels. A hidden difference is zero on those edges precisely when the row and column labels agree along each edge, i.e. have a common value per connected component. The trace condition on component labels t_C is sum |C| t_C=0 mod 2.

## All boards

The marked graph distinguishes all boards exactly when the only allowed component assignments are globally constant. This happens if the graph is connected, or if it has precisely two odd-sized components. At three or more components there is at most one independent parity equation, so extra assignments survive. The minimum number of fixed cells is 2n−2: isolate one vertex and place a spanning tree on the other 2n−1 labels (which still contain both sides).

For the adaptive lower bound, pick a board with row sums all 1 and column sums all 0 (a single full column supplies it). The two unequal end scalars of the nonsplit flag give a full fiber of size 2^(2n−2) by the classification. Every binary decision tree needs depth at least 2n−2 on that fiber. The fixed construction attains it.

## Nonconstant margins

One full queried row forces every surviving b label to be constant, so it rules out all hidden varying-margin differences. For optimality let V be the linear space of component assignments satisfying the parity condition. A bank succeeds on this class iff V is contained in the union of the subspaces “all row labels equal” and “all column labels equal,” by the realization above. A vector space cannot be covered by two proper subspaces. Thus all labels on one side must be forced equal. If that side touches only one component, that component needs at least n+1 vertices and at least n edges. If it touches exactly two components, their equality must be the single parity equation: both are odd and all other components must be even. Any component not touching that side is an isolated vertex on the other side, hence odd, so there are no others. This needs at least 2n−2≥n edges. Three or more components on the selected side cannot be collapsed by just one parity equation. The adaptive upper bound is one bit: the full spectral read tells us the two candidates, and any differing cell suffices.

For the probability, a fixed side's margin is uniform on F₂ⁿ, hence constant with probability 2^(1−n). The two margins are jointly uniform on the equal-total pairs. There are four constant pairs (n even), giving intersection probability 2^(3−2n). This conclusion uses no asymptotic approximation.

## Replay

Exhaustively test all possible fixed marked-cell subsets at orders two and four against the realizable additive differences.

```js
function pop(x){let n=0;while(x){x&=x-1;n++;}return n;}
function check(n){
 const states=[];
 for(let a=0;a<1<<n;a++)for(let b=0;b<1<<n;b++){
  if((pop(a)^pop(b))&1)continue;
  let d=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++)if((a>>i^b>>j)&1)d|=1<<(i*n+j);
  if(d)states.push([d,a>0&&a<(1<<n)-1&&b>0&&b<(1<<n)-1]);
 }
 let full=99,generic=99;
 for(let q=0;q<1<<(n*n);q++){
  const k=pop(q);if(k>=full&&k>=generic)continue;
  if(k<full&&!states.some(([d])=>!(d&q)))full=k;
  if(k<generic&&!states.some(([d,g])=>g&&!(d&q)))generic=k;
 }
 return [n,full,generic];
}
if(JSON.stringify([check(2),check(4)])!=="[[2,2,2],[4,6,4]]")throw Error("budgets");
```
