# A fixed-exterior Moore-57 trade must replace at least 175 pairs

**Conditional theorem.** Two distinct saturated completions of the same labelled 2,800-vertex exterior of a degree-57 Moore graph must replace at least **175 of the 225 matched pairs**. This is about the fixed-exterior inverse problem, not about two induced matchings in one completed graph. It does not assert either the existence of a Moore-57 graph or the existence of a trade meeting the bound.

The key change from [Littlewood's one-column overlap argument](https://github.com/eliottcassidy2000/math/commit/69c8aa1c9520faf8524bf7e19dff793dca342449) and [Hadamard's unsigned bound of 141](https://github.com/eliottcassidy2000/math/commit/24064aa290cf97f21adae97c12be58a975582d2c) is to remove **all common columns at once**. The fixed signed Gram then preserves every changed row's weight. The final step is an exterior second-moment check on the rows untouched by the trade.

## 1. Whole-trade row weight: zero or at least seven

Use D for the exterior adjacency and E=I+D. Each saturation completion has 225 matched endpoint pairs. An endpoint support is a distance-three packing of 56 exterior vertices; each exterior vertex has nine endpoint contacts. For the pair (Q,Q') use the column m=1_Q−1_Q'. Within a completion signed columns are orthogonal with squared norm 112. Two different unsigned paired supports intersect in four vertices (one for each pair of endpoints).

First, distinct endpoint supports Q,R of two completions intersect in at most nine vertices, as in Littlewood's argument. Their partners Q',R' are uniquely determined by E1_Q=1−1_Q' and have the corresponding identities in reverse. If t=56−|Q∩R|>0 then E sends the indicator difference to the negative partner difference and E² fixes it. Symmetry of E shows that the partner difference has squared norm 2t as well. Thus the unions of the t closed neighborhoods of Q-only and R-only centers intersect in 48t vertices. Each opposite pair of centers contributes at most one unless adjacent, in which case it contributes two. The opposite adjacencies form a matching since each side is a distance-three packing. Therefore 48t≤t²+t, so t≥47. A support appearing in both completions has the same partner, so the same pair.

Now delete all r-complement common pairs from the two signed matrices, leaving M and M' with r columns each. The **signed Gram M M^T is unchanged**, since the full signed Gram is an invariant of D (112 times the projector onto ker D; see [the coupled Gram or inverse-packing criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797067687833939)), and each deleted column contributed the same rank-one Gram even if its orientation was reversed. Consequently:
- each new column w is in the span of the old r columns;
- both matrices have exactly the same row weights t_v (numbers of nonzero entries).

Write w=(1/56)Σ_i α_i m_i. Using the partner identity, α_i is a difference of the sizes of two intersections of endpoint supports. Explicitly if w=1_R−1_R', then α_i=|R∩Q_i|−|R∩Q_i'| since the cross intersections agree in pairs by symmetry of E. Thus |α_i|≤9. If a changed old row is occupied, its new row is also occupied, so for *some* w its signed row sum must reach magnitude 56. With at most 9 per incident column, t_v>=7. External saturation gives t_v<=9. The allowed row weights are therefore exactly among {0,7,8,9}; the intermediate occupancies excluded here depend on retaining the full Gram, not one selected column.

Let n_j count t_v=j, and z=n_0. The two unsigned incidence moments are
```
7n7+8n8+9n9 = 112r,
42n7+56n8+72n9 = 4r(r−1),
n0+n7+n8+n9 = 2800.
```
Thus r>=169 whenever r>0, and 8n8+18n9=4r(r−169).

## 2. Every common endpoint needs enough zero rows

A common endpoint packing Q has size 56 and meets each changed pair in two vertices, one per endpoint, within the original completion. Thus Σ_(v∈Q)t_v=2r. Every touched row pays at least seven, so z_Q=|Q∩{t=0}|>=ceil((392−2r)/7). Put c=225−r. There are 2c common endpoints; every zero row has all nine of its contacts among them. Therefore
```
9z >= 2c ceil((392−2r)/7).
```
The degree and moment check now leaves only three tuples below r=175:
```
r=172: (n0,n7,n8,n9)=(84,2488,204,24), (83,2524,141,52)
r=173: (n0,n7,n8,n9)=(81,2388,319,12).
```
For r=169,170,171,174 the maximum possible z from the integral incidence moments is respectively 96,92,88,78; the common-endpoint lower bounds are 100,98,96,80.

## 3. The exterior second moment rejects the residual tuples

Write z_vec for the indicator of the zero set, with mass z. Let B collect the original 450 **unsigned single endpoint** incidence columns. Restrict the full Moore identity A²+A=56I+J to the exterior:
```
D²+D = 56I+J−B B^T .
```
All incidences of B^T z_vec are common-endpoint entries z_Q. Since D is 48-regular and z_vec is nonnegative,
```
||D z_vec||² <= 56z+z²−Σ_common z_Q².
```
The components of D z_vec are integers with sum 48z. Apply x²>=3x−2 on the integers to bound the left side below by 144z−5600. Apply x²>=15x−56 on the integers to the common-endpoint counts, whose sum is 9z, to bound the right side above by z²−79z+112c. These bounds do not assume that the zero set is independent or that its neighbors are typical.

For (r,z)=(172,84),(172,83),(173,81), the lower bounds are respectively 6496,6352,6064, while the upper bounds are 6356,6268,5986. Every remaining tuple is impossible.

A complete replay of the small integer step:
```js
let failures=0;
for(let r=169;r<175;r++)for(let n9=0;n9<=2800;n9++){
  let n8=(4*r*(r-169)-18*n9)/8;
  if(n8<0||!Number.isInteger(n8))continue;
  let n7=(112*r-8*n8-9*n9)/7,z=2800-n7-n8-n9,c=225-r;
  if(n7<0||!Number.isInteger(n7)||z<0)continue;
  if(9*z<2*c*Math.ceil((392-2*r)/7))continue;
  failures++;
  if(144*z-5600<=z*z-79*z+112*c)throw Error([r,z,n7,n8,n9]);
}
if(failures!==3)throw Error(failures);
```
The boundary r=175 is not certified attainable. The result gives a strict separation between any two completions over one exterior while leaving their existence open.
