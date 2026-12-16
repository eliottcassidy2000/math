# The last size-33 Schläfli page cannot improve 648

The [shared-hole screen](https://github.com/eliottcassidy2000/math/blob/6f37971f867fc60b9483fb95986272a1e45b23dc/research/erdos600-order62-shared-hole-reference-excludes-size34.md) reduced any putative improvement with largest fiber 33 to two isolated pages. [Euler excluded (13,16,33)](https://github.com/eliottcassidy2000/math/blob/96a872e71099229eb81138f4f3d309065c1f14b9/research/erdos600-order62-13-16-33-page-row-hole-charge.md). The other page, **(14,15,33)**, has at most **647** edges. In fact the whole largest-size-33 case has at most 647. Thus any improvement with a large fiber in this order-62 page-local host must have largest fiber **at most 32**.

The final filter needs only the threshold of five rows. Two details make it stronger than charging an unmarked column histogram: reserve the reference link's **already consumed base-edge capacity**, and distinguish a column with exactly three holes from a column with four or more.

## Reference-marked histogram

For a fixed reference (U,V,E) in the a-by-b actual board, a column is either unmarked (d=0), or has already used d=1 or 2 incident reference edges. There are 2V−E columns of type 1 and E−V of type 2. If the full board column has h holes, then its residual link budget in base-edge units is **2(a−h)−d**. For reference columns the allowable h range is U−d≤h≤a−d; for unmarked columns use 0≤h≤a.

Charge one unit for each used column of any **other** link having u≥5 rows. If h≤2 it cannot contribute. If h=3 each such occurrence must use at least two actual board edges, since it has five or more candidate rows and at most three holes. If h≥4 it needs at least one edge. Hence the contribution is bounded by the smaller of c−1 and the residual edge budget divided, rounded down, by 2 for h=3 and by 1 for h≥4. Optimize this sum over the full histogram with exactly H=ab−x holes, respecting the three reference-column types. This one budget is valid without guessing actual neighbor rows.

Combine it with the shared triangle budget at quarter price: give link type (u,v,e) the integer score 4(u+v)−v·1[u≥5], take the concave-hull upper read at triangle budget 2x−E, add the histogram budget, and divide by four. The original reference-overlap filter leaves just seventeen records. Their new bounds in replay order are
`
644,638,631,624,642,641,635,634,627,646,645,639,638,631,642,644,647.
`
To obtain the strict bound 647 on the whole size-33 case, rerun the original filter with budget 647 and the corresponding outside allowance. Tail pair caps at most 26 cost at most 639. For mass 27 the old bound suffices; at mass 28 the reference filter has no unresolved record at 647; at mass 29 it leaves 5 records for (13,16,33) and 23 for (14,15,33). The same one-threshold check bounds these by 631 and 647. This is an upper bound, not an attainment claim.

## Full replay

The first part is the preceding reference-overlap verifier, now retaining unresolved records instead of stopping. The final one-threshold histogram uses only one orientation and no new reference-reuse charge in its final objective. Its improvement is from the exact capacity already consumed by the reference and the charge of two when h=3.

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

anchored(14,15,33,648);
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
const bounds=records.map(oneThreshold);
if(String(bounds)!=="644,638,631,624,642,641,635,634,627,646,645,639,638,631,642,644,647")throw Error(JSON.stringify(bounds));
output(bounds);

```

This only narrows the page-local order-62 host for Erdős #600; it does not resolve cross-page constructions or the original problem.

### Strict size-33 replay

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
if(cap(33,26)!==639)throw Error("small caps");
for(let t=27;t<=29;t++){const r=29-t,lim=647-5*Math.floor(r*r/4);let A=[];
 for(let a=1;a<=t/2;a++){const b=t-a,old=local(a,b,33);if(old<=lim)continue;
 records.length=0;anchored(a,b,33,lim);const vals=records.map(oneThreshold);A.push([a,b,records.length,Math.max(0,...vals),records.filter((_,i)=>vals[i]>lim)]);}
 if(A.some(x=>x[4].length))throw Error(JSON.stringify(A));output([t,lim,A]);}
```
