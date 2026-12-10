# The Frobenius rails need at least nine patch sites

For the fixed 50-site [Frobenius base](slack_seminar_four_axis_plane_box_blocker_61_20261210.md), 11 repairs are known. The following bound rules out shrinking its repair to seven or eight, even if sites may lie outside the first-coordinate-zero plane. This gives a restricted interval of 59–61 for the completed 50-site base, not an unrestricted lower bound.

The 196 demands have first trace bit zero and remaining pattern $001,010,100,111$ at normals $(a,b,b^3/a^2)$, $a,b\ne0$. Any candidate can move to first coordinate zero without losing a demand; collisions with another move only decrease the number of distinct repairs. Thus we can work with triples $(y,z,w)\in\mathbb F_8^3$.

There are 49 demands of each pattern. A point covering a $111$ demand must have full support; at least **six full-support points** are required to meet all 49 demands of this type (exact finite certificate below). A full-support point hits at most six demands of any one singleton pattern. A point with exactly two nonzero coordinates hits 12 of each of the corresponding two singleton patterns and none of the third. An axis point hits 28 of just one singleton pattern.

Now consider at most eight patches, and let $t$ be the number of full-support ones. If $t\ge7$, there is at most one remaining point, which cannot serve all three singleton patterns, while even eight full-support points cover at most $48<49$ demands per pattern. If $t=6$, the at most two remaining points must contribute at least 13 demands to each singleton pattern. Two two-support points can do this on at most two patterns. An axis point and a two-support point cannot do it on the other two patterns. Two axis points miss a pattern entirely. Thus eight patches cannot work.

## Exact certificate for the $111$ subproblem

The first two normal parameters can be scaled independently, with the third then forced. This rescaling preserves the demand family and can send any one full-support repair point to $(1,1,w)$ for some nonzero $w$. For each of those seven starting choices, the verifier branches on an uncovered demand and tries every point that hits it. A branch is rejected if the largest remaining single-point contribution times the number of points left is too small. The same verifier finds a six-point cover of the $111$ demands only.

```js
function mul(a,b){let z=0;while(b){if(b&1)z^=a;a<<=1;if(a&8)a^=11;b>>=1;}return z;}
const sq=a=>mul(a,a),tr=a=>a^sq(a)^sq(sq(a)),E=[1,2,4,3,6,7,5];
const A=[],B=Array.from({length:49},()=>[]);
for(let p=1;p<512;p++){
 const y=p>>6,z=p>>3&7,w=p&7, hist=Array(8).fill(0); let M=0n;
 for(let i=0;i<49;i++){
  const j=i/7|0,k=i%7,c=E[((3*k-2*j)%7+7)%7];
  const v=4*tr(mul(E[j],y))+2*tr(mul(E[k],z))+tr(mul(c,w));
  hist[v]++; if(v===7)M|=1n<<BigInt(i);
 }
 const s=+(y!==0)+ +(z!==0)+ +(w!==0);
 if(s===3&&Math.max(hist[1],hist[2],hist[4])>6)throw Error("full support");
 if(s===2&&[hist[1],hist[2],hist[4]].sort((a,b)=>a-b).join()!=="0,12,12")throw Error("two support");
 if(s===1&&[hist[1],hist[2],hist[4]].sort((a,b)=>a-b).join()!=="0,0,28")throw Error("axis");
 if(M){const x=[M,p];A.push(x);for(let i=0;i<49;i++)if((M>>BigInt(i))&1n)B[i].push(x);}
}
function wt(m){let n=0;while(m){m&=m-1n;n++;}return n;}
const memo=Array.from({length:6},()=>new Set());
function search(M,k){
 if(!M)return true;
 if(!k||memo[k].has(M))return false;
 if(wt(M)<=k*Math.max(...A.map(([h])=>wt(h&M)))){
  const i=(M&-M).toString(2).length-1;
  for(const [h] of B[i])if(search(M&~h,k-1))return true;
 }
 memo[k].add(M);return false;
}
let full=(1n<<49n)-1n;
for(let w=1;w<8;w++){
 const h=A.find(([,p])=>p===72+w)[0];
 if(search(full&~h,4))throw Error("five cover");
}
const certificate=[73,254,351,493,275,418];
for(const p of certificate)full&=~A.find(([,q])=>p===q)[0];
if(full)throw Error("six cover");
console.log("111 budget = 6; all-pattern budget >= 9");
```
