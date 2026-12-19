# The public singleton ambiguity table through six erroneous cells

Extend [the one-error graph](https://github.com/eliottcassidy2000/math/blob/304121401657828b72337286598cabf96e504279/research/littlewood-elementary-singleton-permanent-one-cell-ambiguity.md) of the 143 elementary-rule singleton histories. The exact graph for each budget f through six has the following counts:

| Wrong physical cells f | Permanent conflicting pairs | First tick exposing every separable pair | Finest robust grouping | Largest robust subcatalog |
|---:|---:|---:|---:|---:|
| 1 | 27 | 6 | 128 | 129 |
| 2 | 35 | 10 | 127 | 128 |
| 3 | 41 | 14 | 127 | 127 |
| 4 | 41 | 18 | 127 | 127 |
| 5 | 41 | 22 | 127 | 127 |
| 6 | 41 | 26 | 127 | 127 |

A conflict means full distance at most 2f, since the two corruption balls then meet. The deadline is for certifying all *separable pairs*, not necessarily the smallest deadline for a chosen maximal subcatalog. The plateau at 41 is verified through f=6 only.

## Certificate

Take the published 143 diagram representatives from their first four ticks. For each pair add the number of distinct differing cells within the two cones. A disagreement in background is treated as infinity at that tick: a finite panel with 2f+1 distinct exterior positions would already separate that pair. Explicitly iterate the rules up to tick 64, but stop earlier if the two configurations agree and a common normalized row, including the background bit, recurs while they stay equal. Normalizing means trimming to the finite deviation interval and keeping the background; the exact common translated evolution repeats by translation invariance. This early stop certifies that the accumulated distance is final. For the quoted error budgets every pair without that certificate already has more than 2f mismatches. Thus no permanent edge depends on extrapolating a simulation.

For each nonedge record the first tick crossing 2f; the maximum is the stated exact deadline. Robust groups are connected components of the conflict graph. The largest robust subcatalog is its independence number, evaluated directly in the small components; no pair in a component can be distinguished merely by changing read order if its corruption balls intersect.

```js
function tracks(H){
 const a=[];
 for(let rule=0;rule<256;rule++){
 let x=[1],bg=0,rec=[];
 for(let t=0;t<=H;t++){
   rec.push([bg,...x]);
   const z=(i)=>i<0||i>=x.length?bg:x[i];
   let y=[];for(let j=-1;j<=x.length;j++)y.push(rule>>(4*z(j-1)+2*z(j)+z(j+1))&1);
   bg=rule>>(7*bg)&1;x=y;
 }
 a.push(rec);
 }
 return a;
}

function canonical(row,t){const [bg,...x]=row,l=x.findIndex(v=>v!==bg),r=x.findLastIndex(v=>v!==bg);return l<0?[bg,"",0]:[bg,x.slice(l,r+1).join(""),l-t];}

function total(){
 const A=tracks(64),classes=[...new Map(A.map((a,j)=>[JSON.stringify(a.slice(0,5)),j])).values()], C=[];
 for(let i=0;i<classes.length;i++)for(let j=0;j<i;j++){
  const u=classes[i],v=classes[j];let d=0,merged=0,done=0;const old=new Map(),dist=[0];
  for(let t=1;t<=64;t++){
    const [b,...x]=A[u][t],[c,...y]=A[v][t];if(b!==c)d=Infinity;else for(let k=0;k<x.length;k++)d+=x[k]!==y[k];dist.push(d);
    if(JSON.stringify(A[u][t])!==JSON.stringify(A[v][t])){merged=0;old.clear();continue;}
    const [bg,q]=canonical(A[u][t],t), tag=bg+":"+q;
    if(!merged)merged=t;
    if(old.has(tag)){done=t;break;}
    old.set(tag,t);
  }
  C.push({u,v,d,done,dist,merged});
 }
 const data=[];
 for(let e=1;e<=6;e++){
   const E=C.filter(r=>r.d<=2*e);if(E.some(r=>!r.done))throw Error(E.filter(r=>!r.done));
   const deadline=Math.max(...C.filter(r=>r.d>2*e).map(r=>r.dist.findIndex(x=>x>2*e)));
   const cc=[];let U=new Set(classes);
   while(U.size){
    let c=[U.values().next().value];U.delete(c[0]);
    for(let i=0;i<c.length;i++)for(const {u,v} of E){const w=u===c[i]?v:v===c[i]?u:null;if(U.delete(w))c.push(w);}
    cc.push(c);
   }
   let best=0;
   for(const c of cc){
    if(c.length>24)throw Error("large component");
    let m=0;for(let mask=1;mask<1<<c.length;mask++){
     if(E.some(({u,v})=>c.includes(u)&&c.includes(v)&&(mask>>c.indexOf(u)&1)&&(mask>>c.indexOf(v)&1)))continue;
     m=Math.max(m,mask.toString(2).replace(/0/g,"").length);
    }
    best+=m;
   }
   data.push([e,E.length,deadline,cc.length,best]);
 }
 const want=[[1,27,6,128,129],[2,35,10,127,128],[3,41,14,127,127],[4,41,18,127,127],[5,41,22,127,127],[6,41,26,127,127]];
 if(JSON.stringify(data)!==JSON.stringify(want))throw Error("census");
 return data;
}
console.log(total());
```
