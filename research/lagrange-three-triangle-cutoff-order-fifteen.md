# No three-reversal quartic improvement above order 11

Let d=‖S'S'ᵀ−(nI−J)‖²_F/4 for a doubly regular initial tournament. The three-reversal witness of cost 80 at Paley(11) is isolated from every larger possible order: for n≥15, any three legal triangle reversals leave d≥12(n−3).

## Local ledger

The net reversed edges form a balanced directed subgraph, because every move preserves scores. Their odd count e is 3,5,7,9. Write D for their original skew matrix on their support, A for the initial induced skew matrix there. The exact identity (from the exterior Gram block and D1=0) is
d=4en + ‖AD+DA−2D²‖²_F −2‖DA‖²_F.
Thus finite shape checks can allow every possible internal comparison without requiring a DRT completion. For e=3 the result is the single-triangle cost; e=5 is a directed pentagon and costs at least 20n−140 by the elementary bound in the [order-11 witness](https://github.com/eliottcassidy2000/math/commit/73a4948d318d60f6c40b19efd82693954c045072).

For e=7, cycle decomposition gives a heptagon or a triangle and a quadrangle sharing zero vertices, one vertex, or two opposite vertices of the quadrangle. They cannot share adjacent vertices without sharing an edge. The exact local minima of d−28n over all host fills for these four shapes are respectively −228, −228, −196, −196. Hence d≥28n−228.

For e=9, no edge canceled. The three edge-disjoint cycles are the actual original directed triangles. The three shapes of support at most seven are a bouquet, a two-overlap chain, and a three-overlap ring, respectively. Their local minima of d−36n are −300, −316, −348. For support eight, a figure-eight and a disjoint triangle cost at least 24n−136 and 12n−36 separately. The Gram-defect cross interaction is linear in the figure-eight edge matrix, since the disjoint triangle lives on separate vertices. Split the figure-eight edge matrix into its two triangles; each pair interaction is at least −96 by the [independent disjoint-move law](https://github.com/eliottcassidy2000/each-problem/commit/24df4f11444678cb8dc6f515a750519b3ab0f33d). Hence d≥36n−364. At support nine the three disjoint triangles give d≥36n−396 by that same law.

All bounds meet or exceed 12(n−3) at n≥15. The e=9, support-nine estimate is the only branch that can reach equality at n=15; equality requires all three pair interactions to be −96. Its realizability is not claimed. For n>15 equality can arise only from a net single triangle.

## Exact local replay

The loop fixes the first orientation using global converse and enumerates every remaining triangle/cycle orientation and every unused internal arc. The squared Gram sign is immaterial.
```js
const seven=()=>{
const shapes=[[[0,1,2,3,4,5,6]],[[0,1,2,3],[4,5,6]],[[0,1,2,3],[0,4,5]],[[0,1,2,3],[0,2,4]]];
return shapes.map(T=>{
const m=Math.max(...T.flat())+1;const pos=[];const D=Array.from({length:m},()=>new Int8Array(m));const B=D.map(r=>r.slice());for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(!T.some(t=>t.some((x,k)=> (x===i&&t[(k+1)%t.length]===j)||(x===j&&t[(k+1)%t.length]===i))))pos.push([i,j]);
let min=Infinity,num=0,witness;
for(let o=0;o<(1<<(T.length-1));o++){
for(let t=0;t<T.length;t++){const v=T[t],s=t&&((o>>(t-1))&1)?-1:1;for(let k=0;k<v.length;k++){const i=v[k],j=v[(k+1)%v.length];B[i][j]=D[i][j]=s;B[j][i]=D[j][i]=-s}}
for(let mask=0;mask<1<<pos.length;mask++){
for(let a=0;a<pos.length;a++){const [i,j]=pos[a];B[i][j]=mask>>a&1?1:-1;B[j][i]=-B[i][j]}
let cross=0,inside=0;
for(let i=0;i<m;i++)for(let j=0;j<m;j++){let f=0,g=0;
for(let k=0;k<m;k++){f+=D[i][k]*B[k][j];if(j>i)g+=D[i][k]*D[j][k]*2-B[i][k]*D[j][k]-D[i][k]*B[j][k]}
cross+=f*f;if(j>i)inside+=g*g*2;
}
const val=inside-2*cross;
if(val<min){min=val;num=0;witness={o,mask}}if(val===min)num++;
}}
return {T,m,min,num,witness,checks:(1<<(T.length-1))*2**pos.length}
})};
const nineSmall=()=>{
const shapes=[[[0,1,2],[0,3,4],[0,5,6]],[[0,1,2],[0,3,4],[1,5,6]],[[0,1,2],[0,3,4],[1,3,5]]];
return shapes.map(T=>{
const m=Math.max(...T.flat())+1;const pos=[];const D=Array.from({length:m},()=>new Int8Array(m));const B=D.map(r=>r.slice());for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(!T.some(t=>t.includes(i)&&t.includes(j)))pos.push([i,j]);
let min=Infinity,num=0,witness;
for(let o=0;o<4;o++){
for(let t=0;t<3;t++){const v=T[t],s=t&&((o>>(t-1))&1)?-1:1;for(let k=0;k<3;k++){const i=v[k],j=v[(k+1)%3];B[i][j]=D[i][j]=s;B[j][i]=D[j][i]=-s}}
for(let mask=0;mask<1<<pos.length;mask++){
for(let a=0;a<pos.length;a++){const [i,j]=pos[a];B[i][j]=mask>>a&1?1:-1;B[j][i]=-B[i][j]}
let cross=0,inside=0;
for(let i=0;i<m;i++)for(let j=0;j<m;j++){let f=0,g=0;
for(let k=0;k<m;k++){f+=D[i][k]*B[k][j];if(j>i)g+=D[i][k]*D[j][k]*2-B[i][k]*D[j][k]-D[i][k]*B[j][k]}
cross+=f*f;if(j>i)inside+=g*g*2;
}
const val=inside-2*cross;
if(val<min){min=val;num=0;witness={o,mask}}if(val===min)num++;
}}
return {T,m,min,num,witness,checks:4*2**pos.length}
})};
console.log(seven(),nineSmall());
```
