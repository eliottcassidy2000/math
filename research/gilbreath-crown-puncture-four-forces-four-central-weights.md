# A single light row puts the thirteen-wheel crown below 188

In the thirteen-coordinate two-directed-difference problem, any family of size at least **188** uses only weights **5, 6, 7, 8**. In particular, at the [current ceiling 195](https://github.com/eliottcassidy2000/math/blob/f3c847ab11b546c293a179300cf17b8e40e949ea/research/gilbreath-thirteen-wheel-capacity-195-named-deficit-ledger.md) each shore has just one nonordinary weight. This is an analytic reduction of the 195 search, not an improvement to that ceiling or a prime-wall claim.

## Puncture the marked support

Fix a row S of weight k. Every other row has t≤k−2 points in S and u≥2 off S. Inside a fixed intersection with S the off-S rows retain both directed differences ≥2. For any such family its immediate lower shadows are an antichain, disjoint among original rows. On m remaining points each row of size u consumes u/C(m,u−1) of a random maximal chain; chain mass sums to at most 1. For k=2, m=11 and the smallest possible cost is 1/77, so the full family has at most 78 rows. For k=3, m=10 and the smallest cost is 1/42, with four allowed intersections, so the full family has at most 169 rows. Complementing gives the same ceilings for weights 11 and 10, respectively. Weights 0,1,12,13 already prohibit a second row.

Now k=4. Only 0,1,2 points of S are possible in each other row, and 4≤t+u≤9 after the previous reductions. Use just three chain budgets on the **nine** off-S coordinates:
- L0: lower shadows with zero marked points, total capacity 1;
- L1: lower shadows with one marked point, summed over the four distinct names, total capacity 4;
- U2: upper shadows with two marked points, summed over the six distinct pairs, total capacity 6.

Upper shadows are antichains by the complementary directed-difference argument. Within a fixed marked slice the off-S images are antichains, so its chain budget is valid. Marked deletions/additions leave u off-S points, whereas off-S deletions/additions leave u−1/u+1 off-S points. In particular, the t=1 row contributes three ways to U2, each with same unnamed rank u.

Multiply the three budgets by **2394, 630, 2142**, respectively. Each other row contributes at least 95 to the weighted total, as verified on the 18 possible (t,u) by the integer code below. The total budget is 17766, so there are at most 187 other rows. If there are 187, the slack is just 1. Every non-tight row costs at least 5 over 95. Thus all other rows have one of the three tight types (0,5), (1,5), (2,4). Writing their counts as n0,n1,n2, every budget must be exact: each unused unit is a multiple of 1/126, and even the smallest multiplier 630 times 1/126 is larger than 1. The equations are
```
  5 n0 + n1         = 126
        5 n1 + 2 n2 = 504
        3 n1 + 5 n2 = 756.
```
But these force 19 n2 = 2268, impossible. So there are at most 186 other rows, and a four-set (or by complement a nine-set) caps the whole bank at 187.

## The consequence for a large bank

For x low rows and y high rows let D=6x−U and E=V−7y. Then D is literally the number of five-sets and E the number of eight-sets. These identities are exact:
```
sum a_ij = 15x − 5D                 sum b_ij = 21y + 7E
sum_(j≠i) a_ij = 5 lowdeg(i) − d_i  sum_(j≠i) b_ij = 6 highdeg(i) + e_i
```
Here d_i and e_i are the number of five-sets/eight-sets containing i. In particular the global second binomial moment of the weight excess is zero on both shores after complement. The [three-plane tariff](https://github.com/eliottcassidy2000/math/blob/4751133e428cb4d8c388204c217c9edee98f6a82/research/gilbreath-thirteen-wheel-sharp-two-moment-shadow-tariff.md) therefore needs only its first plane at the 195 frontier; the two higher-weight inventory branches cannot occur. This also removes the exceptional weight-two term in the 11 slice.

## Integer replay

```js
const C = (n,k) => k<0 || k>n ? 0 : k===0 ? 1 : C(n-1,k-1)+C(n-1,k);
for (const [n,a] of [[11,77],[10,42]])
 for(let u=2;u<=n;u++) if(a*u<C(n,u-1)) throw Error('first punctuation');
const tight=[];let total=0;
for(let t=0;t<=2;t++)for(let u=2;u<=9;u++){
 if(u+t<4||u+t>9)continue;total++;
 const L0 = t===0 ? u*252/C(9,u-1) : t===1 ? 252/C(9,u) : 0;
 const L1 = t===1 ? u*252/C(9,u-1) : t===2 ? 2*252/C(9,u) : 0;
 const U2 = t===2 ? (9-u)*252/C(9,u+1) : t===1 ? 3*252/C(9,u) : 0;
 const gain = 2394*L0 + 630*L1 + 2142*U2 - 95*252;
 if(!Number.isInteger(gain)||gain<0||(gain>0&&gain<5*252))throw Error([t,u,gain]);
 if(gain===0)tight.push([t,u]);
}
if(total!==18||JSON.stringify(tight)!=='[[0,5],[1,5],[2,4]]')throw Error('tight rows');
if(2394+4*630+6*2142!==17766||17766-187*95!==1||2268%19===0)throw Error('integrality');
```
