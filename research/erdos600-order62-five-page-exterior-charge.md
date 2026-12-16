# A simultaneous exterior charge for the five Schläfli head pages

Choose a maximum head fiber of size c in an order-62 page-local Schläfli lift. Its ten neighboring base fibers form five disjoint pairs; the remaining sixteen base vertices induce a triangle-free graph. Let v be the total mass on those sixteen. The established five-pair bound counts the head pages separately, then gives exterior allowance v times the sum of the larger fibers of the five pairs, plus floor(v²/4).

There is a second bound at the **same v**. A triangle with an edge from a head neighbor to an exterior vertex has exactly one head-neighbor vertex: the exterior vertex has only one projection into each page, and different head pairs have no cross edges. Its other two vertices are exterior. Thus any edge from a head-neighbor fiber to an exterior fiber can be charged to an actual exterior-exterior edge through one triangle. Each exterior-exterior edge belongs to at most two triangles; each such triangle adds exactly two possible charged mixed edges. The full exterior contribution is at most five times the number of exterior-exterior edges, hence at most **5 floor(v²/4)** by weighted triangle-free compression. This bound uses all five pages at once; it is not the unique-projection result for one distinguished page applied five times.

Take the minimum of the previous charge and this new one **after fixing v** (the two independent knapsack maxima give safe upper bounds). With no head pair above mass t, the following caps result:

| Head c | Pair cap t | Old upper | Joint exterior upper |
| ---: | ---: | ---: | ---: |
| 31 | 27 | 684 | 643 |
| 30 | 27 | 687 | 640 |
| 29 | 27 | 692 | 641 |
| 28 | 27 | 697 | 643 |
| 27 | 26 | 696 | 648 |

Thus at c=28,29,30,31 a putative improvement must mark a head pair of mass at least 28. At c=27 it must mark a head pair of mass at least 27. This is a structural reduction for the fixed page-local host, not a global Erdős #600 bound.

The proof inputs for `local` and the five-pair decomposition are the [original shared-hole screen](https://github.com/eliottcassidy2000/math/blob/6f37971f867fc60b9483fb95986272a1e45b23dc/research/erdos600-order62-shared-hole-reference-excludes-size34.md). Replay below:
```js
function local(a,b,c){
 let best=0;
 for(let x=1;x<=a*b;x++){
  const H=a*b-x, W=Array(2*a+1).fill(-1);W[0]=0;
  for(let u=1;u<=a;u++)for(let v=1;v<=b;v++){
   const w=Math.max(u,v,u*v-H);
   if(w<=2*Math.min(u,v))W[w]=Math.max(W[w],u+v);
  }
  const hull=[];
  for(let w=0;w<W.length;w++)if(W[w]>=0){
   const s=W[w];
   if(hull.length&&s<=hull.at(-1)[1])continue;
   while(hull.length>=2){
    const [a,b]=hull.at(-2),[c,d]=hull.at(-1);
    if((d-b)*(w-c)>(s-d)*(c-a))break;
    hull.pop();
   }
   hull.push([w,s]);
  }
  let u=c*hull.at(-1)[1];
  for(let j=1;j<hull.length;j++)if(c*hull[j][0]>=2*x){
   const [v,a]=hull[j-1],[w,b]=hull[j];
   u=c*a+Math.floor((2*x-c*v)*(b-a)/(w-v));break;
  }
  best=Math.max(best,x+u);
 }
 return best;
}

function both(c,tmax){
 const S=62-c,G=Array.from({length:tmax+1},(_,t)=>Array.from({length:(t>>1)+1},(_,a)=>[t-a,local(a,t-a,c)]).filter(z=>z[0]<=c));
 let best=0,xx=null;
 for(let v=0;v<=S;v++){
  const P=G.map(T=>Math.max(...T.map(x=>x[1]))),Q=G.map(T=>Math.max(...T.map(([b,e])=>e+v*b)));
  let d=Array(S-v+1).fill(-Infinity),D=d.slice();d[0]=D[0]=0;
  for(let j=0;j<5;j++){let e=d.map(()=>-Infinity),E=e.slice();for(let m=0;m<d.length;m++)for(let t=0;t<=Math.min(tmax,m);t++){e[m]=Math.max(e[m],d[m-t]+P[t]);E[m]=Math.max(E[m],D[m-t]+Q[t]);}d=e;D=E;}
  let f=Math.min(d.at(-1)+5*Math.floor(v*v/4),D.at(-1)+Math.floor(v*v/4));if(f>best){best=f;xx=v;}
 }return [best,xx];
}

const bounds=[[31,27,643],[30,27,640],[29,27,641],[28,27,643],[27,26,648]];
for(const [c,t,want] of bounds){const [got]=both(c,t);if(got!==want)throw Error(JSON.stringify([c,t,got,want]));}
console.log(bounds);

```
