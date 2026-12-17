# The two-axis switch holds on a full rectangle of integer moduli

On the fixed published 24-tile contact diagram and box, constrain full widths modulo a and full heights modulo b. The exact minimum maximum full-area error to any distinct positive layout with the same named contacts is **min(3960a,3465b)** for every pair of integers 1≤a≤2110 and 1≤b≤3071, with no dyadic or divisibility restriction. This extends the [power-of-two axis law](https://github.com/eliottcassidy2000/math/commit/8eb22a8627f8520a480d04f16e6871eb0e5203bf).

Proof. Write L=min(3960a,3465b). By incidence, the sums of products of the width and height changes is zero. If any tile changes on both axes, then some tile has both changes of the same sign. On a tile with original dimensions w,h such a common decrease costs at least ah+bw−ab (and requires w>a,h>b). A common increase costs at least ah+bw+ab. For a decrease either h≥3960 or w≥3465 guarantees cost strictly above L, using positivity of w−a and h−b. For an increase either inequality likewise suffices. The only tile with both h<3960 and w<3465 is tile 19, (w,h)=(2688,3300). For that tile the difference between the decrease bound and L, as a function of real b at fixed a, is piecewise linear: slope 2688−a−3465 below b=8a/7 and slope 2688−a above it. The minimum is at that switch and equals a(2412−8a/7), strictly positive when a≤2110. The increase bound is larger. Thus any layout with error at most L has disjoint width and height changes.

For disjoint changes, at error <L all width edges of original height ≥3960 and all height edges of original width ≥3465 must retain their lengths. In each of the two graphs these heavy edges, together with the two fixed boundary vertices as starting points, reach every vertex (replay below). Then both coordinate lists are unchanged. Conversely the original width slide by +a of lines 5376,7168 and the original height slide by −b of line 7890 preserve all contacts and reach the two costs independently; the exact interval replay checks them. This is a fixed-diagram geometric bound, not an exclusion of changed contact diagrams.

```js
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

for(let a=1;a<=2110;a++){
 const r=rect(G[0][1].map(v=>v===5376||v===7168?v+a:v),G[1][1]);
 if(!fits(r)||err(r)!==3960*a)throw Error(a);
}
for(let b=1;b<=3071;b++){
 const r=rect(G[0][1],G[1][1].map(v=>v===7890?v-b:v));
 if(!fits(r)||err(r)!==3465*b)throw Error(b);
}
if(orig.filter(([x,X,y,Y])=>X-x<3465&&Y-y<3960).map(z=>orig.indexOf(z)+1).join()!=="19")throw Error("both small");
for(const [i,[E,V]] of G.entries()){
 const R=V.map(()=>[]),cap=i?3465:3960;
 E.forEach(([u,v],j)=>{const z=orig[j],cost=i?z[1]-z[0]:z[3]-z[2];if(cost>=cap){R[u].push(v);R[v].push(u);}});
 const S=new Set([0,V.length-1]),todo=[...S];
 while(todo.length)for(const v of R[todo.pop()])if(!S.has(v)){S.add(v);todo.push(v);}
 if(S.size!==V.length)throw Error("heavy contact connectivity");
}
```
