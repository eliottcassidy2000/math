# Endpoint-conditioned mean tariff forces regularity; fourteen-event excess 28

2026-12-22. Following Euler's [sharp thirteen-event excess 22](https://github.com/eliottcassidy2000/math/commit/b5d1a6917763de7200a9799fd093c6b192d89287), the next rung is **28**. The main transfer is an all-size endpoint-conditioning lemma that compresses near-extremizers before enumeration.

## The endpoint difference lemma

Consider an m×b binary bank whose columns are all balanced (weight m/2 for even m, either floor(m/2) or ceil(m/2) for odd m). Let r_i be the number of ones at named row i. For a uniform row order conditioned to start at i and end at j, let C_ij be the expected total cheapest column insertion cost. Then
```
C_ij - C_ji = delta_m (r_j-r_i),
delta_(2n)=2-1/n,
delta_(2n+1)=2n/(n+1).
```
For equal endpoint bits reversal of the named endpoints preserves the distribution. For different bits compare the common inner word, first 1 last 0 vs first 0 last 1. For even m the inner walk is a bridge, and for odd m choose the minority-one version, ending at -1. Write M for maximum prefix height of the inner walk including the empty prefix. The first order has maximum 1+M, the second max(0,M-1). Their difference is 2 except at M=0, where it is 1. For even m the ballot probability of M=0 is 1/n, for odd m it is 2/(n+1) (Catalan ballot counts). The majority-one odd version has the same difference by complement plus reversal, which preserves the cost. Summing each named column proves the identity.

If every row order costs >=T, then every C_ij>=T and for every unordered row pair
```
C_ij + C_ji >= 2T+delta_m |r_i-r_j|.
```
Let A be the common unconditional expected total cost. Sum over pairs:
```
delta_m sum_(i<j)|r_i-r_j| <= m(m-1)(A-T).
```
Nonconstant integer row sums have pairwise absolute difference sum >=m-1. Thus **if A-T<delta_m/m, every row sum is equal.** This gives an exact regularity gate independent of Johnson full-orbit equality. In particular near-maximal cost can require a regular incidence matrix even when the unconditional mean is not integer.

## Fourteen events

Bipartite cases with smaller shore <=5 have FAS<14 from the direct mean tariffs (complete the host and use unit weights). For 6×8, unconditional maximum is 8·1.9=15.2; a cost-15 bank must have all balanced columns, as a single weight-2/4 column loses 11/30>0.2 and more unbalanced ones lose even more. For 7×7, the maximum is 7·(76/35)=15.2; a single weight-2/5 column loses 58/105>0.2 and more unbalanced ones lose more. These means come from the uniform prefix walk; at seven rows the sums over the C(7,k) masks for k=0..7 are 0,6,34,76,76,34,6,0.

Both near-extremal banks have A-T=1/5<delta_m/m. Thus 6×8 has row sum exactly 4. For 7×7 equality of row sums forces the seven columns all to have weight 3 or all weight 4: their total weight is 21+t, divisible by 7. Complement/reverse reduces to weight 3, row sum 3.

Fix one column to 012 by row symmetry. Only **976** regular 6×8 multisets and **3,152** regular 7×7 multisets remain. Exact replay verifies an order with cost <=14 in each bank:
```js
function check(n,m,r,expected){
 const P=[];function perm(a,b){if(!b.length)P.push(a);else for(let x of b)perm([...a,x],b.filter(y=>y!==x))}
 perm([],Array.from({length:n},(_,i)=>i));
 const pc=x=>x.toString(2).replace(/0/g,"").length,M=Array.from({length:1<<n},(_,i)=>i).filter(x=>pc(x)===3);
 const D=M.map(a=>P.map(o=>{let x=0,h=0;for(let j of o){x+=a>>j&1?1:-1;h=Math.max(x,h)}return 3-h}));
 const deg=Array.from({length:n},(_,i)=>i<3?1:0),B=[0];let count=0;
 function rec(i,min){
  if(i===m){if(deg.some(x=>x!==r))return;count++;for(let j=0;j<P.length;j++){let z=0;for(let b of B)z+=D[b][j];if(z<=14)return}throw Error("bank "+B)}
  for(let q=min;q<M.length;q++){let a=M[q],ok=true;for(let j=0;j<n;j++){let d=deg[j]+(a>>j&1);if(d>r||d+(m-i-1)<r){ok=false;break}}if(!ok)continue;for(let j=0;j<n;j++)deg[j]+=a>>j&1;B.push(q);rec(i+1,q);B.pop();for(let j=0;j<n;j++)deg[j]-=a>>j&1}
 }
 rec(1,0);if(count!==expected)throw Error("count "+count);
}
check(6,8,4,976);check(7,7,3,3152);
```
For nonbipartite triangle-free hosts of size 14, the shortest odd-cycle bound E<=43 follows from l+2(14-l)+floor((14-l)^2/4), maximized at l=5. The affine neighborhood credit h(d)>=49d/30−16/5 holds at all d<=13 by direct exact tariff substitution. Therefore FAS<= (4/15) E+16/5 <= 44/3<15. No dense host census is needed.

For the lower witness, take six rows, all four triples inside a fixed four-row set and their four complementary triples. Any circular order has at most two of those four inside triples contiguous: deleting the two outside labels leaves at most four consecutive included rows, hence at most two length-three intervals. Balanced complementary pair cost is six minus the range of the signed walk, with range 3 exactly at contiguity. Sum of four ranges <=2·3+2·2=10; total cost >=24−10=14, attained when the four labels are adjacent in order. Combined with the bounds, maximum FAS=14, excess=28.

## Three archived perspectives
- [Zeckendorf order recovered from covariance](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/littlewood_zeckendorf_ferrers_covariance_order_recovery_20261212.md): an aggregate Gram entry can hide named positioning; conditioning on the two endpoints turns an order statistic into an exact directional row imbalance.
- [Shannon's order-27 regular tournament row variance](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/shannon_27_regular_tournament_row_variance_carousel_paley_20261212.md): equal row degree is a first-moment constraint, not equality of the full row-distance distribution. The gate forces it, after which actual marked bank geometry remains.
- [Ballot-column Newton ratios and metallic alternation](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-3010-ballot-column-newton-ratios-and-metallic-alternation.md): the exact Catalan/ballot count of inner paths that do not cross zero supplies the endpoint correction, rather than a Gaussian approximation.

Local star repair only; no unrestricted #151 conclusion.
