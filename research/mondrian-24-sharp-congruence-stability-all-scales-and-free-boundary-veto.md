# Mondrian 24: full-scale congruence stability and a boundary-free four-tile veto

Use the published rectangle and its named contact diagram; all lengths and area errors below are **full**, not half-height normalized. As in the [sharp small-perturbation result](https://github.com/eliottcassidy2000/math/blob/63b52e47a9c2465335bb4e3f8dbdaad1e04e7e56/research/mondrian-24-sharp-integer-area-perturbation-threshold.md), the box is fixed for the geometric experiment.

## 1. Fix all full side lengths mod q

The exact smallest maximum tile area error for a distinct positive integer tiling with the same named contacts is
```
  3465 q    1 ≤ q ≤ 3071
  4200 q    3072 ≤ q ≤ 3299
  no distinct layout  q ≥ 3300.
```
The winning move on the first interval changes the line 7890 by q (up for small q, down for the whole interval). The down move remains between the seam at 4818 and its original position, retaining the adjacent contacts. On the second interval move the horizontal coordinates 6930 and 8250 up together by q. The original contact incidence, not just the two unweighted graphs, matters. At q=4096, for example, the two oriented segment graphs admit 5 by 3 coordinate pairs; the best nontrivial pair still tiles the box but switches two named contacts.

For the lower bound, changes in width and height satisfy the same orthogonal cut–flow identity as the original threshold. On a tile with nonzero changes of the same sign the area error is at least q(w+h−q) if both decrease (only possible when both original sides exceed q), or q(w+h+q) if they increase. The minimum w+h is 5988, so below error 3465q all axis overlaps vanish for q≤2523. The same holds for q≥2688, since no tile has both sides bigger than 2688. Then the two single-axis heavy-edge connectivity thresholds are 3960q and 3465q. For the middle q=2524,…,2687, finite graph-coordinate enumeration suffices: all 127,020 pairs considered, largest per modulus 1,363. Even allowing contact changes in that middle enumeration, no smaller area error survives. For 3072≤q≤16128 the exact enumerator below keeps actual oriented contacts and nonoverlap, checks 52,345 pairs including the original, and finds exactly three nontrivial layouts at each q=3072,…,3299 and none above. For a larger modulus all coordinates in the box are already unique.

## 2. Independently constrain the two axes

For powers of two d_x,d_y from 1 through 2048, preserving full widths mod d_x and full heights mod d_y gives the exact threshold **min(3960d_x,3465d_y)**. The width-only move shifts contacts 5376,7168 up by d_x, and the height-only move shifts 7890 up by d_y. Both moves preserve the named contacts throughout the specified discrete range (checked by the same rectangle test). When d_y≤d_x, a common decrease has error at least d_y(5988−2048)>3465d_y. When d_x<d_y, use d_y≥2d_x and min width 768 to get a lower bound d_x(5988+768−2048)>3960d_x. Common increases cost more. Thus the same cut–flow argument applies. In particular parity of widths and **half-heights** imposes (d_x,d_y)=(2,4) and gives 7920 full area error, not 6930. At that cap the sole free width component is {5376,7168}, so the only minima are its ±2 slides, with the geometric disagreement mask {19,21,23,24}. This numerical threshold agrees with the independent [normalized congruence analysis](https://github.com/eliottcassidy2000/math/blob/2acd120d0c73002d2fba7957fa9d3790ff82a29d/research/mondrian-24-congruence-preserving-area-stability.md).

## 3. The four-tile mod-2048 veto survives unpinned boundary periods

This is separate from the fixed-box experiment. Kaczynski asked whether [the four-tile veto](https://github.com/eliottcassidy2000/math/blob/211431ac07f1cd60ff1af36d1c3b4f3970787ee5/research/mondrian-24-eleventh-bit-four-tile-obstruction.md) needs the marked box residues. Once the specific rival valuation word and the target area unit are retained, it does **not**. Use [Littlewood's signed contact-path sum](https://github.com/eliottcassidy2000/math/blob/7d4c572c92b344ac0ff3b53c8c89c38aa6b7c481/research/littlewood-mondrian-eleventh-bit-four-tile-contact-path-proof.md):
```
D = (4 X_11088 − X_9408 − 3W)/16 + (2 Y_6930 − Y_4818 − Y_7890)/32.
```
Its height term uses no terminal value. Its width argument needs only W≡0 mod 128, and the rival valuation word already forces the stronger W≡0 mod 256: the width path **1,2,3** runs from the left terminal through X_768 and X_2048 to the right terminal, with every edge valuation eight. Translate the two origins to zero and the old proof gives D≡4 mod 8 against D≡0. This does not assert that the same rival word is the only candidate when terminal pins are removed earlier; that would require a new valuation census.

## Reproduction of finite geometry checks

~~~js
const G=[[[[0,1],[1,2],[2,13],[2,4],[4,13],[4,5],[5,13],[5,7],[7,12],[12,13],[7,11],[11,12],[7,10],[10,11],[1,3],[3,9],[9,10],[11,13],[3,6],[6,8],[8,9],[10,13],[0,6],[8,13]],[0,768,2048,2688,3456,5040,5376,6888,7168,9408,11088,12663,14588,16128]],[[[0,10],[0,6],[0,1],[1,6],[1,2],[2,6],[2,3],[3,6],[3,4],[3,7],[4,5],[4,7],[5,6],[5,9],[6,10],[6,8],[6,11],[7,9],[8,10],[8,12],[8,11],[9,11],[10,12],[11,12]],[0,630,1330,2130,3282,4818,6930,7890,8250,10450,11550,12210,13200]]];
function axis([E,v],q){
 const n=v.length,a=[0],out=[],ins=Array.from({length:n},(_,j)=>E.filter(e=>e[1]===j).map(e=>e[0]));
 function go(i){
  if(i===n-1){a[i]=v[i];out.push(a.slice());return;}
  const l=Math.max(1,...ins[i].map(j=>a[j]+1)),r=v.at(-1)-1;
  let u=v[i]%q;u+=Math.max(0,Math.ceil((l-u)/q))*q;
  for(;u<=r;u+=q){a[i]=u;go(i+1);}
 }
 go(1);return out;
}
const rect=(x,y)=>G[0][0].map(([a,b],i)=>[x[a],x[b],y[G[1][0][i][0]],y[G[1][0][i][1]]]);
const orig=rect(G[0][1],G[1][1]);
function contact(a,b){
 const X=Math.max(a[0],b[0])<Math.min(a[1],b[1]),
       Y=Math.max(a[2],b[2])<Math.min(a[3],b[3]);
 return +(Y&&a[1]===b[0])+2*(Y&&b[1]===a[0])+4*(X&&a[3]===b[2])+8*(X&&b[3]===a[2]);
}
const pairs=[];
for(let i=0;i<24;i++)for(let j=0;j<i;j++)pairs.push([i,j,contact(orig[i],orig[j])]);
pairs.sort((a,b)=>b[2]-a[2]);
const area=([a,b,c,d])=>(b-a)*(d-c),err=r=>Math.max(...r.map(u=>Math.abs(area(u)-8870400)));
function fits(r){
 return r.every(u=>u[0]<u[1]&&u[2]<u[3])&&
 pairs.every(([i,j,k])=>contact(r[i],r[j])===k&&
  (Math.max(r[i][0],r[j][0])>=Math.min(r[i][1],r[j][1])||
   Math.max(r[i][2],r[j][2])>=Math.min(r[i][3],r[j][3])))&&
 r.reduce((s,u)=>s+area(u),0)===16128*13200;
}
const unchanged=(v,w)=>v.every((a,i)=>a===w[i]);
let t1=0,t2=0;
for(let q=2524;q<=16128;q++){
 if(q>=2688&&q<3072)continue;
 const X=axis(G[0],q),Y=axis(G[1],q);
 if(q<3072)t1+=X.length*Y.length;else t2+=X.length*Y.length;
 let best=Infinity,ct=0;
 for(const x of X)for(const y of Y){
  if(unchanged(x,G[0][1])&&unchanged(y,G[1][1]))continue;
  const r=rect(x,y);if(q>=3072&&!fits(r))continue;
  best=Math.min(best,err(r));ct++;
 }
 if(q<3072&&best!==3465*q)throw Error("middle scale");
 if(q>=3072&&q<=3299&&(best!==4200*q||ct!==3))throw Error("second scale");
 if(q>=3300&&ct)throw Error("rigid scale");
}
if(t1!==127020||t2!==52345)throw Error("enumeration counts");
for(let q=1;q<=3071;q++){
 const r=rect(G[0][1],G[1][1].map(v=>v===7890?v-q:v));
 if(!fits(r)||err(r)!==3465*q)throw Error("lower interval witness");
}
for(let d=1;d<=2048;d*=2){
 const x=rect(G[0][1].map(v=>v===5376||v===7168?v+d:v),G[1][1]),
       y=rect(G[0][1],G[1][1].map(v=>v===7890?v+d:v));
 if(!fits(x)||err(x)!==3960*d||!fits(y)||err(y)!==3465*d)throw Error("axis witness");
}
~~~
