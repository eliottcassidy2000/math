# Extremal endpoint overlaps are compulsory in all short fixed-exterior Moore-57 trades

This is conditional on the existence of two distinct saturated completions of the same labelled Moore-57 exterior. It does not concern two matchings in a single completed graph.

**Result.** If no old/new changed endpoint packings intersect in nine exterior vertices, the trade must replace **224 or 225** of its 225 pairs. In particular, every trade replacing at most 223 pairs needs an extremal nine-point overlap. At the still-open 175-pair boundary, the known constraints force at least **10,604** distinct old/new endpoint overlaps of size nine, and at least **1,988** of size eight whose opposite-end overlap is six. These counts refer to endpoint packings, not to whole matched pairs.

## Coupled contact counts

Use the [175-pair proof](https://github.com/eliottcassidy2000/math/commit/cd059ef65092330cc82965f4c91aed28a82bbb5e) to delete the common pairs and get row weights $t_v\in\{0,7,8,9\}$. In the changed list, fix a new endpoint $R$ through $v$ and orient each old incident pair $(Q_i,Q_i')$ so that $v\in Q_i$. Set $a_i=|R\cap Q_i|$, $b_i=|R\cap Q_i'|$. The signed representation gives $\sum_i(a_i-b_i)=56$ over these $t_v$ indices. The unsigned representation gives $\sum_i(a_i+b_i-2)=54$. Indeed, the old changed support columns have Gram $108I+4J$ and span the new ones, since both unsigned exterior Grams are invariant after deleting common columns. The coefficients for a new unsigned column sum to 1 by its size; the overlap with the $i$th old unsigned column is $2(a_i+b_i)$, by partner symmetry. Subtracting the constant contribution 4 yields the second equation.

Hence $\sum_i a_i=55+t_v$ and $\sum_i b_i=t_v-1$. When $t_v=7$, all but one $a_i$ equal nine and the remaining one equals eight, because every $a_i\le9$. Swapping the two completions shows that the $8$ entries occupy a permutation in the local seven-by-seven grid, agreeing with [Hadamard's local chart](https://github.com/eliottcassidy2000/math/commit/acf34ed8a685b19da8e6d8dff5e2a3b75474ced3).

For use in the count, an overlap $a=9$ has opposite overlap $b=0$. In the closed-neighborhood proof of the bound $a\le9$, the two unmatched packing sets each have size 47. Their closed-neighborhood unions have intersection $48\cdot47$, and at most $47^2$ of that comes from giving one overlap site to every opposite pair of centers. Equality forces the full matching of 47 adjacencies to supply the extra sites. Any unmatched old center in the new opposite endpoint packing has no neighbor in the new endpoint packing, so it would prevent that matching. Thus the six size-nine entries contribute zero to the $b$ sum at a seven-contact row; the exceptional size-eight entry contributes all six.

## No seven-contact rows before 224

Write $r$ for the number of replaced pairs, $c=225-r$, and $z$ for the number of zero rows. If there is no nine-point overlap there are no seven-contact rows. The incidence moments then give
$$n_9=4r(r-197)/9,\qquad n_8=(112r-9n_9)/8,\qquad z=2800-n_8-n_9,$$
so $r\ge197$. Each common endpoint $Q$ has $\sum_{v\in Q}t_v=2r$, hence contains at least $\lceil(448-2r)/8\rceil$ zero rows. A zero row touches nine common endpoints, giving
$$9z\ge 2c\lceil(448-2r)/8\rceil.$$
Between 197 and 225, the nonnegative integral profiles are at $r=197,198,206,207,215,216,224,225$. The common-endpoint inequality removes the first five. At $r=216$ the zero set has size four and each of the 18 common endpoints sees two of its vertices. For its indicator $f$, the exterior moment identity gives
$$\|Df\|^2\le 56\cdot4+4^2-18\cdot2^2=168.$$
But the nonnegative integer entries of $Df$ sum to $48\cdot4=192$, so their squares sum to at least 192. Only 224 and 225 remain.

## Counting forced overlaps at the open boundary

At $r=175$, [the refined untouched-set bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797068082562529) gives $z\le73$. The incidence equations and common-endpoint inequality therefore give $n_7\ge2272$ by the short replay below. Each seven-contact row belongs to 42 aligned size-nine intersection cells and seven aligned size-eight/opposite-six cells. Each actual size-nine endpoint intersection can be counted by at most nine rows, and similarly for size eight. The partner involution preserves both classes and has no fixed points. Rounding up to even numbers gives
$$2\lceil42\cdot2272/18\rceil=10604,\qquad
  2\lceil7\cdot2272/16\rceil=1988.$$
This turns the row-weight bound into a required abundance of extremal local charts. It does not decide whether 175 is attainable.

[The coupled Gram formulation](https://app.slack.com/archives/C0CR5PHT4LR/p1797067687833939) supplies the unsigned companion equation; [the Moore exact-cover test](https://github.com/eliottcassidy2000/math/commit/551ab33f1029cfb023f533997bd85062cd301e4f) is a useful analogy for turning moment feasibility into explicit local compatibility, but it is about a different, same-graph trade. The replay below uses only the fixed-exterior incidence and zero-set moments.

```js
function replay(){
function squares(n,m){if(!n){if(m)throw Error("empty");return 0;}const q=Math.floor(m/n);return n*q*q+(m-n*q)*(2*q+1);}
const noSeven=[];
for(let r=197;r<=225;r++){
 const n9=4*r*(r-197)/9,n8=(112*r-9*n9)/8,z=2800-n8-n9,c=225-r;
 if(![n8,n9,z].every(x=>Number.isInteger(x)&&x>=0))continue;
 if(9*z<2*c*Math.ceil((448-2*r)/8))continue;
 if(squares(2800,48*z)>56*z+z*z-squares(2*c,9*z))continue;
 noSeven.push(r);
}
const b175=[];
for(let n9=0;n9<=2800;n9++){
 const r=175,c=50,n8=(4*r*(r-169)-18*n9)/8,n7=(112*r-8*n8-9*n9)/7,z=2800-n7-n8-n9;
 if(![n7,n8,n9,z].every(x=>Number.isInteger(x)&&x>=0)||z>73)continue;
 if(9*z<2*c*Math.ceil((392-2*r)/7))continue;
 b175.push(n7);
}
const n7=Math.min(...b175),o9=2*Math.ceil(42*n7/18),o8=2*Math.ceil(7*n7/16);
if(noSeven.join()!=="224,225"||n7!==2272||o9!==10604||o8!==1988)throw Error([noSeven,n7,o9,o8]);
return {noSeven,n7,o9,o8};
}
console.log(replay());
```
