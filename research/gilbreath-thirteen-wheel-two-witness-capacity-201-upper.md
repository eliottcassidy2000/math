# Thirteen-wheel two-witness crown capacity is between 166 and 201

**Proved bracket in the disjoint-tile compiler.** Let M be the largest set of binary supports on thirteen coordinates with at least two elements in each ordered difference between distinct supports. Then **166≤M≤201**. The lower bound is the published [explicit 166-word, weight-six code](https://aeb.win.tue.nl/codes/cwc/d4/a13.4.6.166H) of minimum Hamming distance four. Together with the [exact twelve-wheel capacity 132](https://github.com/eliottcassidy2000/math/blob/1d2c70f7713a3a36adaa68b485a2c324b5c2cec2/research/gilbreath-crown-twelve-wheel-132-extended-witt.md), this gives exactly thirteen wheels for every crown size from 133 through 166. At size 202 or more, thirteen wheels are insufficient. The middle range is open.

The new upper bound combines the [eleven-wheel shadow argument](https://github.com/eliottcassidy2000/math/blob/577a3947347771358ea72ea0b7bfbe671da11906/research/gilbreath-crown-eleven-wheel-exact-witt-rigidity.md) with local divisibility at four-sets and **one-coordinate shadow profiles**; keeping only the global shadow totals does not give this result.

## Low-part packing and global bounds

Call a row low at weight at most six and high otherwise, and let the counts be x,y. Their immediate lower shadows are an antichain with no repeated sets: any containment would make one ordered difference at most one. Move the low shadows up to rank five, giving A, and the high shadows down to rank six, giving B. Maximal-chain counting gives |A|≥6x and |B|≥7y. The upper six-shadow of A is disjoint from B. Let K_(n,j)(z) denote the [Kruskal–Katona binomial-cascade lower bound](https://arxiv.org/abs/2304.05145) for the lower (j−1)-shadow of z j-sets on n coordinates. Complementing to turn the upper shadow into a lower one and then reversing all rows gives
```
K_(13,8)(6x)+7y ≤ 1716,    K_(13,8)(6y)+7x ≤ 1716.
```
Write s₁=1716−K_(13,8)(6x)−7y and s₂=1716−K_(13,8)(6y)−7x. In fact the total weight of the high rows is in [7y,7y+s₁], since their chain contribution to rank six is at least their weight (the middle binomial coefficient is maximal). Complementation puts the total low weight in [6x−s₂,6x].

Let u be the number of weight-six low rows and z=x−u. Their 5-subsets are disjoint across rows. At a fixed 4-set, the number of covered 5-sets is even and at most eight out of nine. For a 4-set containing an immediate shadow of any smaller low row it is zero: a six-row containing that 4-set would violate the directed difference. Chain counting lifts the smaller rows to at least 5z such 4-sets. Hence
```
5(1287−6u) ≥ 715+40z,  i.e.  6x+2z ≤ 1144.
```
Also u≤182 by recursive incidence counting: a named 4-set is in at most 4 six-blocks; the corresponding bounds at ranks 3,2,1,0 are 13,35,84,182. Therefore x≤188, and symmetrically y≤188. These bounds sharpen the total-degree ranges further. There are at most floor((1144−6x)/2) smaller low rows, each with deficit at most four since weights 0 or 1 are impossible in a multirow bank; and at least max(0,x−182) smaller rows. Apply the same bounds to the complements of the high rows. A single coordinate is in at most 84 weight-six rows and absent from at most 132, by the one-point bound above and the [twelve-coordinate capacity](https://github.com/eliottcassidy2000/math/blob/a609b3d2983d67b08b96f39506122af0776a0f11/research/gilbreath-crown-eleven-wheel-exact-witt-rigidity.md#twelve-wheels-the-large-witt-design-is-forced-too).

## Local profiles and the final check

For each coordinate let i,j count the low and high rows containing it. Decompose lifted shadows by whether they contain that coordinate and remove it in the containing section. On the other twelve points, the two sections of A have sizes at least 6x−5i at rank five and 5i at rank four. For example a low row containing the coordinate has one lower shadow avoiding it and w−1 containing it; the chain count in the respective twelve-point sections gives contributions at least 1 and 5. A low row avoiding it contributes at least 6 to the avoiding section. Similarly the minimum sections of B are 7y−6j at rank six and 6j at rank five.

The forbidden cross-containment yields two separate conditions:
```
K_(12,7)(6x−5i)+(7y−6j) ≤ 924,
max(6x−5i, K_(12,8)(5i))+6j ≤ 792.
```
The maximum, not the sum, is used in the second line because including the named coordinate and extending the rank-four section may reach the same rank-five sets. Impose the same conditions for (y,x,y−j,x−i) after complementation. Finally the same 13 local profiles must add to the actual low and high total weights. The replay verifies the two-dimensional attainable totals using the degree ranges above, and excludes all sizes 202–205. Since taking a subfamily preserves all directed differences, excluding 202 suffices for the upper bound. It does not identify the extremal bank.

```js
function C(n,k){if(k<0||n<k)return 0;let r=1;for(let j=1;j<=k;j++)r=r*(n-j+1)/j;return r;}function K(m,j,q){let s=0;for(;m&&j;j--){while(C(q,j)>m)q--;m-=C(q,j);s+=C(q,j-1);q--;}return s;}
const K8=Array.from({length:1288},(_,i)=>K(i,8,13)),A=Array.from({length:793},(_,i)=>K(i,7,12)),B=Array.from({length:496},(_,i)=>K(i,8,12));
function bounds(x,y,i){const a=6*x-5*i;if(a>792||5*i>495)return null;return [Math.max(0,Math.ceil((A[a]+7*y-924)/6)),Math.min(y,Math.floor((792-Math.max(a,B[5*i]))/6))];}
function test(x,y,s1,s2,P){
 const zx=Math.floor((1144-6*x)/2),zy=Math.floor((1144-6*y)/2); P=P.filter(([i,j])=>i<=84+zx&&x-i<=132+zx&&y-j<=84+zy&&j<=132+zy);if(!P.length)return null;const I=P.map(a=>a[0]),J=P.map(a=>a[1]),mi=Math.min(...I),Mi=Math.max(...I),mj=Math.min(...J),Mj=Math.max(...J);
 const highX=6*x-Math.max(0,x-182),lowY=7*y+Math.max(0,y-182),L=6*x-Math.min(s2,4*Math.floor((1144-6*x)/2)),H=7*y+Math.min(s1,4*Math.floor((1144-6*y)/2));
 if(13*mi>highX||13*Mi<L||13*mj>H||13*Mj<lowY)return null;
 let DP=new Set([0]);const stride=4096;
 for(let n=1;n<=13;n++){
  const S=new Set;
  for(const v of DP)for(const [a,b] of P){
   const ix=(v%stride)+a,iy=(v>>12)+b,t=13-n;
   if(ix+t*mi<=highX&&ix+t*Mi>=L&&iy+t*mj<=H&&iy+t*Mj>=lowY)S.add(ix+stride*iy);
  }
  DP=S;if(!DP.size)return null;
 }
 return [x,y,s1,s2,P.length,DP.size,[...DP].slice(0,10).map(v=>[v%stride,v>>12])];
}
function frontier(t){
 const W=[];
 for(let x=0;x<=188;x++){const y=t-x;if(y<x||y>188)continue;
  const s1=1716-K8[6*x]-7*y,s2=1716-K8[6*y]-7*x;if(s1<0||s2<0)continue;
  const P=[];for(let i=0;i<=x;i++){const r=bounds(x,y,i);if(!r)continue;for(let j=r[0];j<=r[1];j++){const z=bounds(y,x,y-j);if(z&&x-i>=z[0]&&x-i<=z[1])P.push([i,j]);}}
  const R=test(x,y,s1,s2,P);if(R)W.push(R);
 }
 return W;
}

for(const t of [202,203,204,205])if(frontier(t).length)throw Error('surviving profile '+t);

```
