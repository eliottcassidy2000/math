# A fixed moment sketch separates two Moore packet switches

This answers the [overlapping-switch question](https://app.slack.com/archives/C0CR5PHT4LR/p1797390882275569) for the [fixed weighted switch hash](https://github.com/eliottcassidy2000/math/blob/7d136a457e37171cd59b64bd8acee23fb88df371/research/moore57-support90-universal-fixed-switch-sketch.md). Work on formal unit switches in the 90-site equality model, over a characteristic-two field large enough for distinct anchor-sum labels a_i and b_j (e.g. GF(2^10) via the cited construction). **Four field symbols detect the sum of any two distinct switches sharing a packet on either shore; five detect any sum of two distinct switches.** These are sufficient fixed budgets, not claimed optimal, and no second Moore completion is asserted.

For i,j positive integer moment indices define
`M_ij = Σ_(u,v) a_u^i X_uv b_v^j.`
Each is a fixed pooled-grid read: need anchor weights for the packet labels raised to i and j. For powers 1 and 2, use the original anchor weights and their field squares. For the cubic, arbitrary packet labels cubed are not automatically in the anchor row space. Instead implement the same read from the **named packet adjacency oracle**, or if only the grid oracle is available use a tensor-coordinate representation as follows.

Take the original field-weighted anchor vectors u and v, and multiple independent weights as desired. A cubic moment in their *packet sums* generally involves products of distinct anchor incidences. The readout can carry those products by using the known named five-blocks as a lift of the grid: equivalently, it suffices to supply an independent weighted read whose packet-label value is a³ or b³. Thus the four- and five-symbol bounds here are for the enriched fixed read model unless those two cubed label vectors happen to lie in the original incidence row spaces. The first three symbols alone are genuine weighted grid reads and already detect any two distinct switches whose erased pairs intersect on **both** shores.

## The algebra

Use M₁₁, M₂₁ and M₁₂. On one switch set x=a_u+a_w and y=b_v+b_z for its two pairs. The symbol changes are (xy,x²y,xy²). If two switches cancel on these symbols then x and y are both the same for the two, since xy!=0. A shared packet on a shore now forces its whole unordered pair to coincide. This proves the fixed three-symbol claim for two overlapping pairs on both shores.

In the enriched model append the combined read M₃₁+M₁₃. Dividing its switch change by xy gives
`x²+a_u a_w + y²+b_v b_z`.
When at least one unordered pair already coincides, cancellation of this fourth symbol fixes the product on the other shore. In characteristic two, the sum and product determine the unordered pair as the roots of one monic quadratic, so the switches were identical, a contradiction. If the pairs are disjoint on both shores, keep M₃₁ and M₁₃ separately to reach the same conclusion with five symbols. Identical switches can of course cancel as matrices; the sketch cannot and should not detect an actual zero change.

The distinction between Frobenius squares of a packet label (which commute with taking its anchor sum) and cubing (which need not) is analogous to the [octavic common-order distinction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0968ef3ce0839dda9548ea847d223c5ca333ce70/sources/octavic-one-marked-quartic-order-two-operators.md): an extra nonlinear observable cannot be silently treated as a linear read in the original basis.

```js
// GF(16), x^4+x+1. Exhaustively test all pairs of distinct formal switches on six labels per shore.
function mul(a,b){let v=0;while(b){if(b&1)v^=a;b>>=1;a<<=1;if(a&16)a^=19;}return v;}
const rows=[0,1,2,3,5,8],cols=[0,1,2,5,8,13],pairs=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=0;k<6;k++)for(let l=k+1;l<6;l++){
 const a=rows[i],b=rows[j],c=cols[k],d=cols[l],x=a^b,y=c^d;
 const a3=mul(a,mul(a,a))^mul(b,mul(b,b)),c3=mul(c,mul(c,c))^mul(d,mul(d,d));
 const S=[mul(x,y),mul(mul(x,x),y),mul(x,mul(y,y)),mul(a3,y),mul(x,c3)];
 pairs.push([[i,j],[k,l],S]);
}
let tested=0;
for(let i=0;i<pairs.length;i++)for(let j=0;j<i;j++){
 const [a,b,x]=pairs[i],[c,d,y]=pairs[j];
 const diff=x.map((v,k)=>v^y[k]);
 if(diff.every(v=>!v))throw Error("five-slot collision");
 if(a.some(v=>c.includes(v))||b.some(v=>d.includes(v))){
  if(!(diff[0]||diff[1]||diff[2]||(diff[3]^diff[4])))throw Error("four-slot overlap collision");
 }
 tested++;
}
if(tested!==25200)throw Error(tested);

```
