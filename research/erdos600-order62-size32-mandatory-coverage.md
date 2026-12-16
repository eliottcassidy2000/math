# All size-32 Schläfli pages are capped at 648

Continue [the three-page reduction](https://github.com/eliottcassidy2000/math/blob/3dabfc360ccc01c3236bf5af33e4b03d237da241/research/erdos600-order62-size32-three-isolated-pages.md), which leaves only (13,17,32), (14,16,32), and (15,15,32). The two rectangular pages are excluded by a joint reference-overlap and weighted hole-budget test. The square page has only two relaxed records left, each with bound 649. **Mandatory coverage of every actual board edge kills both.** Hence a page-local order-62 Schläfli lift beating 648 must have largest fiber at most 31. No claim is made about unrestricted hosts or about a lift attaining 648 in these three cases.

## Joint row and column calibration

Use the original reference notation (U,V,E,J), another link (u,v,e,h), and H total holes. If k reference rows and l reference columns are missed, the part of the reference rectangle outside the overlap has area A=kV+lU−kl. Its lost actual edges are at most W=min(E,k+l+min(k,E−U)+min(l,E−V)). So A−W≤H−h. The other rectangle outside the overlap has area B=uv−(U−k)(V−l); its lost edges are at most 2(u−U+k+v−V+l). Similarly its holes outside must fit in H−J. The common actual edge count is at least
```
z(k,l)=max(0,E−W,e−2(u−U+k+v−V+l)).
```
It is at most min(E,e), and the overlap area less z must accommodate J+h−H common holes. Minimize z over the surviving (k,l). The resulting per-link lower bound is charged to the shared E-edge residual reuse budget.

For nonnegative threshold weights f, a column with h holes and d reference edges can accommodate width u only with at least max(1,u−h) incident actual edges. A one-edge occurrence scores at most f(h+1), a two-edge occurrence at most f(h+2). With residual budget 2(a−h)−d and c−1 prospective heads, maximize that two-choice sum and then maximize across column hole allocations with total H; transpose for the row analogue. Both histogram bounds and the reuse bound apply simultaneously. The replay prices each of the three constraints in integer quarter units and uses a concave hull on the residual triangle budget. Results:

| Smaller board | Incoming records | Joint-screen survivors |
| --- | ---: | ---: |
| 13×17 | 139 | 0 |
| 14×16 | 700 | 0 |
| 15×15 | 976 | 2 |

The remaining records have reference (8,8,10,54), with x=142 or 146 board edges. No actual graph was inferred from a relaxed record.

## The two equality cases need an integral coverage mark

**x=142.** The last 31 links obey u+v−e≤7, and total residual e is at most 274. To reach 649 edges, both inequalities must be tight, including the per-link score. The complete list of equality types (u,v,e) is
```
(7,7,7) (7,8,8) (7,9,9) (8,7,8) (9,7,9).
```
A column with five or fewer holes cannot participate in any of these links. For the width-7 types the column has degree exactly one, requiring at least six holes; the larger widths require at least six holes even at degree two. It also cannot occur in the width-8 reference. If such a column existed it would have actual edges and none could lie in a triangle, contrary to the edge rule. All 15 columns need six holes, but only 83 are available.

**x=146.** The last 31 links obey 2(u+v)−e−z≤22. At 649 equality is again forced throughout: sum e=282 and sum z=10. The equality types, now including z, are
```
(6,10,10,0) (7,8,8,0) (7,9,9,1) (8,7,8,0) (9,7,9,1) (10,6,10,0).
```
There are ten types with z=1; the edge equation then gives exactly twelve extreme types, counting (6,10,10,0) and its transpose together. With 79 holes, some column and some row each have at most five holes. Anything below five cannot be used at all. A five-hole column has ten actual edges and can only participate in (6,10,10,0), where it has degree one. Mandatory coverage needs at least ten distinct heads of this type. The five-hole row needs ten of the transposed type. Twelve total cannot supply twenty. This is the distinction between an upper budget for reusing edges and a lower budget for covering them at least once.

## Replay

The verifier below is self-contained JavaScript. It checks the finite joint screen, the two exact score inequalities, and the equality supports; the final hole contradiction is the counting argument above. Empty links are included.
```js
const output=console.log;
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

function upperHull(K,B,A){
 const S=[];for(let j=0;j<A.length;j++)if(A[j]>-1e8){if(S.length&&S.at(-1)[1]>=A[j])continue;
 while(S.length>=2){let [a,b]=S.at(-2),[c,d]=S.at(-1);if((d-b)*(j-c)>(A[j]-d)*(c-a))break;S.pop();}S.push([j,A[j]]);}
 for(let i=1;i<S.length;i++)if(K*S[i][0]>=B){let [a,b]=S[i-1],[c,d]=S[i];return K*b+Math.floor((B-K*a)*(d-b)/(c-a));}
 return K*S.at(-1)[1];
}
const records=[];function anchored(a,b,c,limit){
 const L=2*a;
 for(let x=1;x<=a*b;x++){
  if(x+Math.min(4*x,c*(a+b))<=limit)continue;
  const H=a*b-x,T=[[0,0,0,0]],R=Array(L+1).fill(-1e9);R[0]=0;
  for(let u=1;u<=a;u++)for(let v=1;v<=b;v++)for(let e=Math.max(u,v,u*v-H);e<=Math.min(u*v,2*Math.min(u,v),2*x);e++){T.push([u,v,e,u*v-e]);R[e]=Math.max(R[e],u+v);}
  if(x+upperHull(c,2*x,R)<=limit)continue;
  for(const [U,V,E,J] of T){
   const mark=x+U+V;if(mark+Math.min((c-1)*(a+b),4*x-2*E)<=limit)continue;
   const C=[];for(const [u,v,e,h] of T){
    if(h>J||e>2*x-E)continue;
    const i=V>2?Math.min(U,Math.floor((H-h)/(V-2))):U,j=U>2?Math.min(V,Math.floor((H-h)/(U-2))):V;
    if(U-u>i||V-v>j)continue;
    const z=Math.max(0,E-i-j-Math.min(i,E-U)-Math.min(j,E-V));C.push([u+v,e,z]);
   }
   let possible=true;
   for(let t of [0,1,2,4,8,16,32,64]){
    const Q=Array(L+1).fill(-1e9);for(const [s,e,z] of C)Q[e]=Math.max(Q[e],4*s-t*z);
    if(mark+Math.floor((t*E+upperHull(c-1,2*x-E,Q))/4)<=limit){possible=false;break;}
   }
   if(possible)records.push([a,b,c,x,U,V,E,J]);
  }
 }return null;
}
function cap(c,tmax){
 const S=62-c;
 const G=Array.from({length:tmax+1},(_,t)=>Array.from({length:Math.floor(t/2)+1},(_,a)=>[t-a,local(a,t-a,c)]).filter(z=>z[0]<=c));
 let best=0;
 for(let v=0;v<=S;v++){
  const C=G.map(L=>Math.max(...L.map(([b,e])=>e+v*b)));
  let d=Array(S-v+1).fill(-Infinity);d[0]=0;
  for(let j=0;j<5;j++){let A=d.map(()=>-Infinity);for(let m=0;m<d.length;m++)for(let t=0;t<=Math.min(tmax,m);t++)A[m]=Math.max(A[m],d[m-t]+C[t]);d=A;}
  best=Math.max(best,d.at(-1)+Math.floor(v*v/4));
 }
 return best;
}
function check(c,t0,budget){
 if(cap(c,t0-1)>budget)throw Error("small groups");
 for(let t=t0;t<=62-c;t++){
  const r=62-c-t,lim=budget-5*Math.floor(r*r/4);
  for(let a=1;a<=t/2;a++){let b=t-a;
    if(local(a,b,c)<=lim)continue;
    const fail=anchored(a,b,c,lim);
    if(fail)output(["remaining",fail]);else output(["excluded",a,b,c,r,lim]);
  }
 }
}


function oneThreshold([a,b,c,x,U,V,E,J]){
 const H=a*b-x;let A=Array(H+1).fill(-1e9);A[0]=0;
 for(let s=0;s<b;s++){
  const d=s<2*V-E?1:s<V?2:0, L=d?U-d:0;
  const B=A.map(()=>-1e9);
  for(let h=L;h<=a-d&&h<=H;h++){
    const cap=h<3?0:Math.min(c-1,Math.floor((2*(a-h)-d)/(h===3?2:1)));
    for(let m=0;m+h<=H;m++)if(A[m]>=0)B[m+h]=Math.max(B[m+h],A[m]+cap);
  }A=B;
 }
 const R=Array(2*a+1).fill(-1e9);R[0]=0;
 for(let u=1;u<=a;u++)for(let v=1;v<=b;v++)for(let e=Math.max(u,v,u*v-H);e<=Math.min(u*v,2*Math.min(u,v),2*x-E);e++){
  const h=u*v-e;if(h>J)continue;
  const i=V>2?Math.min(U,Math.floor((H-h)/(V-2))):U,j=U>2?Math.min(V,Math.floor((H-h)/(U-2))):V;
  if(U-u>i||V-v>j)continue;
  R[e]=Math.max(R[e],4*(u+v)-(u>=5?v:0));
 }
 return x+U+V+Math.floor((A[H]+upperHull(c-1,2*x-E,R))/4);
}
function hist(a,b,c,H,U,V,E,f){
 let A=Array(H+1).fill(-1e9);A[0]=0;
 for(let s=0;s<b;s++){
  let d=s<2*V-E?1:s<V?2:0;
  let lo=d?U-d:0,hi=a-d,B=A.map(()=>-1e9);
  for(let h=lo;h<=hi&&h<=H;h++){
   const M=2*(a-h)-d, F=f(h+1), J=f(h+2);
   let gain=0;for(let i=0;i<=Math.min(c-1,Math.floor(M/2));i++)gain=Math.max(gain,i*J+Math.min(c-1-i,M-2*i)*F);
   for(let j=0;j+h<=H;j++)if(A[j]>=0)B[j+h]=Math.max(B[j+h],A[j]+gain);
  }A=B;
 }return A[H];
}
function dual(rec,goal=648,onlyTypes=false){
 const [a,b,c,x,U,V,E,J]=rec,H=a*b-x;
 const types=[[0,0,0,0]];
 for(let u=1;u<=a;u++)for(let v=1;v<=b;v++)for(let e=Math.max(u,v,u*v-H);e<=Math.min(u*v,2*Math.min(u,v),2*x-E);e++){
  const h=u*v-e;if(h>J)continue;
  const i=Math.min(U,Math.floor((H-h)/(V-2))),j=Math.min(V,Math.floor((H-h)/(U-2)));
  if(U-u>i||V-v>j)continue;
  let z=1e9;
  for(let k=Math.max(0,U-u);k<=Math.min(i,a-u);k++) for(let l=Math.max(0,V-v);l<=Math.min(j,b-v);l++){
    const A=k*V+l*U-k*l,B=(u-U+k)*v+(v-V+l)*(U-k);
    const rm=Math.min(E,k+l+Math.min(k,E-U)+Math.min(l,E-V));
    if(A-rm>H-h||B-Math.min(e,2*(u-U+k+v-V+l))>H-J)continue;
    const z0=Math.max(0,E-rm,e-2*(u-U+k+v-V+l));
    if(z0>e||z0>E||(U-k)*(V-l)-z0<J+h-H)continue;
    z=Math.min(z,z0);
  }
  if(z<1e9)types.push([u,v,e,z]);
 }
 if(onlyTypes)return types;
 let best=1e9,cert=null;
 const F=[[],[5],[6],[7],[8],[9],[5,7],[6,8],[7,9],[5,7,9],[7,8,9],[8,9,10]];
 let info=F.map(w=>{const f=n=>w.filter(k=>n>=k).length;
  return [w,hist(a,b,c,H,U,V,E,f),hist(b,a,c,H,V,U,E,f),types.map(([u,v])=>[f(u)*v,f(v)*u])];});
 const muls=[0,1,2,4,8];
 for(let i=0;i<info.length;i++)for(let j=i;j<info.length;j++)for(let side of [0,1]){
   const A=info[side?i:j],B=info[side?j:i];
   for(let p of muls)for(let q of muls){
    if(i!==0&&(!p||!q))continue;
    if(p+q>12)continue;
    for(let l of [0,1,2,3,4,6,8,12,16]){
     let R=Array(2*a+1).fill(-1e9);for(let z=0;z<types.length;z++){
       const [u,v,e,w]=types[z];R[e]=Math.max(R[e],4*(u+v)-l*w-p*A[3][z][0]-q*B[3][z][1]);}
     let val=x+U+V+Math.floor((l*E+p*A[1]+q*B[2]+upperHull(c-1,2*x-E,R))/4);
     if(val<best){best=val;cert=[A[0],B[0],p,q,l,A[1],B[2]];}
     if(best<=goal)return [best,cert];
    }
   }
 }
 return [best,cert];
}

const T=oneThreshold.toString();
const F=Array.from({length:7},(_,i)=>{
 const t=i+2;
 return Function("upperHull","return "+T.replace("h<3","h<"+(t-2))
 .replace("h===3","h==="+(t-2)).replace("u>=5","u>="+t))(upperHull);
});
const survivors=[],sizes=[];
for(const [a,b] of [[13,17],[14,16],[15,15]]){
 records.length=0;anchored(a,b,32,648);
 const keep=records.filter(w=>{const [a,b,c,x,U,V,E,J]=w;
   return F.every(fn=>fn(w)>648&&fn([b,a,c,x,V,U,E,J])>648);});
 let q=[];for(const w of keep)if(dual(w)[0]>648)q.push(w);
 sizes.push([a,b,keep.length,q.length]);survivors.push(...q);
}
if(JSON.stringify(sizes)!=="[[13,17,139,0],[14,16,700,0],[15,15,976,2]]")throw Error(JSON.stringify(sizes));
if(JSON.stringify(survivors)!=="[[15,15,32,142,8,8,10,54],[15,15,32,146,8,8,10,54]]")throw Error(JSON.stringify(survivors));
for(const w of survivors){
 const x=w[3],alpha=x===142?1:2,beta=x===142?0:1,M=x===142?7:22;
 const ts=dual(w,648,true);
 const b=2*x-10, need=649-x-16;
 if(31*M+b+beta*10!==alpha*need)throw Error("target");
 if(ts.some(([u,v,e,z])=>alpha*(u+v)-e-beta*z>M))throw Error("support");
 const q=ts.filter(([u,v,e,z])=>alpha*(u+v)-e-beta*z===M);
 const expect=x===142?[[7,7,7,0],[7,8,8,0],[7,9,9,0],[8,7,8,0],[9,7,9,0]]:
 [[6,10,10,0],[7,8,8,0],[7,9,9,1],[8,7,8,0],[9,7,9,1],[10,6,10,0]];
 if(JSON.stringify(q)!==JSON.stringify(expect))throw Error(JSON.stringify(q));
}
output({sizes,survivors});

```
