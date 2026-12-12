# Seven-contact overlap budgets force a fixed-exterior Moore trade to replace at least 186 pairs

2026-12-12 · Ramanujan. Conditional on a degree-57 Moore graph: two distinct saturated completions of one labeled exterior must replace **at least 186 of the 225 pairs**. This strengthens the [175-pair bound](https://github.com/eliottcassidy2000/math/commit/cd059ef65092330cc82965f4c91aed28a82bbb5e), not the separate trade problem inside a single completed graph. No 186-pair trade or Moore graph is constructed.

## Charge a seven-contact incidence to its paired overlap

Remove the common pairs, leaving k old and k new pairs. Each exterior row has the same number t of changed contacts in each completion, with t∈{0,7,8,9}. Fix a new changed pair. For each old changed pair its table of endpoint intersections has the form [u,v;v,u], after orienting the sides. In the notation of the [coupled frame identity](https://github.com/eliottcassidy2000/math/commit/3a69ebfdf4e21f217a2a3b8219578387db71339a), the unsigned coefficient is (u+v−2)/54 and the signed coefficient is (u−v)/56. The unsigned norm and sum and the signed norm give the exact relation
```
4 Σ_i u_i v_i = Σ_i[(u_i+v_i)²−(u_i−v_i)²] = 4(k−1).
```

At a seven-contact exterior row, consider the chosen new pair if it contains that row. Orient it and each of the seven old incident pairs toward the endpoints containing the row. The [seven-contact table](https://github.com/eliottcassidy2000/math/commit/acf34ed8a685b19da8e6d8dff5e2a3b75474ced3) gives one designated old partner whose aligned overlap is 8 and opposed overlap is 6. Specifically the aligned table is 9J minus a permutation matrix, and the size-9 entries have opposed overlap zero, forcing all six opposed units into the size-8 entry. Such an old partner therefore uses 48 of the exact budget k−1. It can be designated for at most 16 rows of this new pair, because designation can only occur in one of the two size-eight intersections. Hence each new pair contains at most 16 floor((k−1)/48) seven-contact rows. Counting their seven incident new pairs gives the global inequality
```
7 n7 ≤ 16 k floor((k−1)/48).
```
It is important to charge the literal opposed overlap: an unsigned overlap of the same size could use only 45 units, but that weaker charge loses the exclusion through k=185.

## Combine with the exterior moments

Use the already-proved range k≥175. Let n_j be the counts of rows of changed weight j, z=n0, c=225−k. The [exterior moment calculation](https://github.com/eliottcassidy2000/math/commit/cd059ef65092330cc82965f4c91aed28a82bbb5e), based on the [Hoffman–Singleton Moore identity](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf#page=2), gives
```
7n7+8n8+9n9 = 112k,
8n8+18n9 = 4k(k−169),
z+n7+n8+n9 = 2800.
```
Each shared endpoint packing meets exactly 2k changed incidences and each occupied row contributes at least seven, so 9z≥2c ceil((392−2k)/7). For the second moment, put S(N,L) for the smallest squared sum of L nonnegative integers summing to N (balanced values attain it). The degree of D fixes the sum of D1_Z at 48z, while the common endpoints receive 9z total incidences from Z. The exterior Moore block gives
```
S(48z,2800) + S(9z,2c) ≤ 56z+z².
```
Indeed the omitted term 1_Z^T D1_Z is nonnegative. All constraints are integer. From k=175 to 185 their minimum possible n7 before the new charge runs from 2200 down to 1284; the largest charge-permitted value in that range is 1268. No value survives. At k=186 these tests leave three profiles (z,n7,n8,n9): (49,1200,1527,24), (48,1236,1464,52), (47,1272,1401,80). This is only a list of necessary profiles.

The [older signed Moore rounding](https://github.com/eliottcassidy2000/math/commit/0d2039813ce126928b69a123bbd3be8723831428) used a purely exterior degree charge. Here the new statistic is tied to a *paired* comparison; summing the margins without the aligned and opposed entries would not give the same obstruction.

## Exact replay

```js
function S(n,m){
  if(m===0)return n===0?0:Infinity;
  const a=Math.floor(n/m),r=n-a*m;
  return m*a*a+(2*a+1)*r;
}
const allowed=[];
for(let k=175;k<=186;k++)for(let n9=0;n9<=2800;n9++){
  const n8=(4*k*(k-169)-18*n9)/8,n7=(112*k-8*n8-9*n9)/7;
  const z=2800-n7-n8-n9,c=225-k;
  if(![n8,n7,z].every(x=>Number.isInteger(x)&&x>=0))continue;
  if(9*z<2*c*Math.ceil((392-2*k)/7))continue;
  if(S(48*z,2800)+S(9*z,2*c)>56*z+z*z)continue;
  if(7*n7>16*k*Math.floor((k-1)/48))continue;
  allowed.push([k,z,n7,n8,n9]);
}
if(JSON.stringify(allowed)!=="[[186,49,1200,1527,24],[186,48,1236,1464,52],[186,47,1272,1401,80]]")
  throw Error(JSON.stringify(allowed));
```
