# The last size-31 Schläfli page cannot beat 648

Continuing the [reference-marked 48-record screen](https://github.com/eliottcassidy2000/abstract-structures/blob/d39409bfa81a1b13a7322f7bbd9e924328d2212b/abstract-concepts/erdos600-marked-reference-low-hole-coverage.md), the isolated page **(15,16,31) has at most 648 edges**. This closes largest fiber 31 in the order-62 page-local Schläfli host; together with the previous screens, any competitor improving 648 in this host must have largest fiber **at most 30**. It does not prove that this page attains 648 or exclude arbitrary graphs.

Two pieces are needed. First, retain the actual path-and-cycle shape of the named reference link rather than just its row and column degree histograms. Then a simple pairwise obstruction rules out the overuse of one ordinary match type. In particular, without an aggregate cap on that type, plausible integer lists with fourteen such links still pass some of the earlier budget cuts.

## Reference components control the shared actual edges

Every reference-link component has degree at most two and degree at least one, hence is a path or an even cycle. A path of odd edge length has equal shores; an even path has one extra vertex on the shore containing its endpoints. Each cycle has equal shores. Enumerate just these component multisets with the given (U,V,E).

For any ordinary head link and any choice of its overlapping reference rows and columns, the induced reference submatrix is forced. Write r,s for the counts of overlapping rows and columns, and z for its actual edges. The ordinary link has p=u−r remaining rows and q=v−s remaining columns. Let X,Y,Z be its actual edges in overlap-row/outside-column, outside-row/overlap-column, and outside/outside, respectively; their sum is e−z.

If r_i counts overlap rows of already induced degree i, then
```
r_0 ≤ X ≤ min(2q, r_0 min(2,q) + r_1 min(1,q)).
```
The lower bound is mandatory incidence, while the three classes allow at most 2,1,0 new uses per row. The symmetric inequality holds for Y. The outside vertices require
```
max(0,p−Y,q−X) ≤ Z ≤ min(pq,2p−Y,2q−X).
```
Finally the shared holes are rs−z. They must be at least J+h−H, with J,h the two link hole counts and H the global total. These joint constraints may still be a relaxation, but any graph supplies one of their allowed profiles. Take the smallest feasible z for each ordinary type, minimizing even across all possible reference shapes. This gives an integer lower bound on reference-edge reuse without guessing which of the eligible shapes occurs.

## Nine is the maximum number of large matching links

When the smaller board has x≥145 actual edges, it has H≤95 holes. An ordinary (8,8,8) link is an induced matching and contains 56 holes. Two such links have at least 112−95=17 common holes. Suppose they overlap in r rows and s columns. If no actual edge is shared, at most eight matching edges are covered by the rows or columns dropped from the first link, so r+s≤8. The overlapping rectangle would have rs≤16 cells, a contradiction. Thus each unordered pair of these matching links shares at least one actual edge.

Any actual edge belongs to at most two head triangles. So among k such matching links the shared edges from distinct pairs are distinct, and the two uses of each must be paid for out of their 8k incidences. This gives binom(k,2)≤4k, or **k≤9**. This same cap is essential even when each constraint against the single reference link passes.

## Exact replay

The 48 scalar input records below are the [marked-reference survivors](https://github.com/eliottcassidy2000/abstract-structures/blob/d39409bfa81a1b13a7322f7bbd9e924328d2212b/abstract-concepts/erdos600-marked-reference-low-hole-coverage.md), in anchored scan order, written as (x,U,V,E,J). The verifier performs the reference-shape refinement and adds the 9-link cap wherever x≥145. It uses the published nonnegative-price budget relaxation; floating pivoting only proposes coefficients and the final bound is checked on all allowed types in integer units. The maximum of all 48 verified bounds is 648. For the three records that survive the shape refinement with bound over 648 when the matching cap is omitted, that cap alone reduces the bounds to 646,646,648.

```js
function checked(n){if(!Number.isSafeInteger(n))throw Error("nonexact integer "+n);return n;}
function upperHull(K,B,A){
 const S=[];for(let j=0;j<A.length;j++)if(A[j]>-1e8){if(S.length&&S.at(-1)[1]>=A[j])continue;
 while(S.length>=2){let [a,b]=S.at(-2),[c,d]=S.at(-1);if((d-b)*(j-c)>(A[j]-d)*(c-a))break;S.pop();}S.push([j,A[j]]);}
 for(let i=1;i<S.length;i++)if(K*S[i][0]>=B){let [a,b]=S[i-1],[c,d]=S[i];return K*b+Math.floor((B-K*a)*(d-b)/(c-a));}
 return K*S.at(-1)[1];
}

function hist(a,b,c,H,U,V,E,f){
 let A=Array(H+1).fill(-1e9);A[0]=0;
 for(let s=0;s<b;s++){
  let d=s<2*V-E?1:s<V?2:0;
  let lo=d?U-d:0,hi=a-d,B=A.map(()=>-1e9);
  for(let h=lo;h<=hi&&h<=H;h++){
   const M=2*(a-h)-d, F=f(h+1), J=f(h+2);
   let gain=0;for(let i=0;i<=Math.min(c-1,Math.floor(M/2));i++)gain=Math.max(gain,i*J+Math.min(c-1-i,M-2*i)*F);
   for(let j=0;j+h<=H;j++)if(A[j]>=0)B[j+h]=Math.max(B[j+h],A[j]+checked(gain));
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



function shist(a,b,c,H,U,V,E,f,g){
 let A=Array(H+1).fill(-1e9);A[0]=0;
 for(let s=0;s<b;s++){
  const d=s<2*V-E?1:s<V?2:0;
  const lo=d?U-d:0,hi=a-d,B=A.map(()=>-1e9);
  for(let h=lo;h<=hi&&h<=H;h++){
   const M=2*(a-h)-d,m=Math.max(0,a-h-d),F=f(h+1),G=g(h+2);
   let gain=-1e9;
   for(let k=0;k<=Math.min(c-1,Math.floor(M/2));k++){
    const l=Math.max(0,m-2*k),u=Math.min(c-1-k,M-2*k);
    if(l<=u)gain=Math.max(gain,k*G+(F>=0?u:l)*F);
   }
   if(gain<-1e8)continue;
   for(let j=0;j+h<=H;j++)if(A[j]>-1e8)B[j+h]=Math.max(B[j+h],A[j]+checked(gain));
  }A=B;
 }return A[H];
}

function simplex(weights,B,S){
 // Bland-like deterministic pivot; returned floating dual is only a suggestion.
 let m=B.length,n=S.length,D=Array.from({length:m+1},()=>new Float64Array(n+1));
 let I=Array.from({length:m},(_,i)=>n+i),J=Array.from({length:n},(_,i)=>i);
 for(let i=0;i<m;i++){D[i].set(weights[i]);D[i][n]=B[i];}
 for(let j=0;j<n;j++)D[m][j]=-S[j];
 for(let it=0;it<10000;it++){
  let j=-1;for(let k=0;k<n;k++)if(D[m][k]<-1e-9&&(j<0||D[m][k]<D[m][j]-1e-9||Math.abs(D[m][k]-D[m][j])<=1e-9&&J[k]<J[j]))j=k;
  if(j<0){let y=new Float64Array(m);for(let k=0;k<n;k++)if(J[k]>=n)y[J[k]-n]=D[m][k];return y;}
  let i=-1;for(let k=0;k<m;k++)if(D[k][j]>1e-9){
   const r=D[k][n]/D[k][j],q=i<0?Infinity:D[i][n]/D[i][j];
   if(r<q-1e-9||Math.abs(r-q)<=1e-9&&I[k]<I[i])i=k;
  }
  if(i<0)return null;
  let v=1/D[i][j];
  for(let r=0;r<=m;r++)if(r!==i&&Math.abs(D[r][j])>1e-13){
   let t=D[r][j]*v;
   for(let k=0;k<=n;k++)if(k!==j)D[r][k]-=D[i][k]*t;
   D[r][j]=-t;
  }
  for(let k=0;k<=n;k++)if(k!==j)D[i][k]*=v;
  D[i][j]=v;[I[i],J[j]]=[J[j],I[i]];
 }return null;
}
function LP(w,shapeTypes=null){
 const [a,b,c,x,U,V,E,J]=w,H=a*b-x,T=shapeTypes??dual(w,648,true),K=c-1;
 const D=[[K,T.map(()=>1),"count"],[2*x-E,T.map(k=>k[2]),"edges"],[E,T.map(k=>k[3]),"repeat"]];
 for(const swap of [0,1]){
  const A=swap?[b,a,c,H,V,U,E]:[a,b,c,H,U,V,E];
  const F=[[],[5],[6],[7],[8],[9],[5,7],[6,8],[7,9],[5,7,9],[7,8,9],[8,9,10]];
  for(const L of F.slice(1)){
   let f=n=>L.filter(t=>n>=t).length;
   D.push([hist(...A,f),T.map(([u,v])=>swap?f(v)*u:f(u)*v),[swap,L]]);
  }
  for(let l=4;l<=10;l++)for(let mode of [1,2,3])for(let sn of [0,1]){
   let f=n=>(sn?1:0)+(mode&1?Number(n>=l):0),g=n=>(sn?2:0)+(mode&2?Number(n>=l):0);
   // If signed (sn=1), shift by degree and subtract the threshold indicator from the narrow types.
   if(sn){f=n=>1-(mode&1?Number(n<l):0);g=n=>2-(mode&2?Number(n<l):0);}
   const B=shist(...A,f,g);if(B<0)return [0,[]];
   D.push([B,T.map(([u,v,e])=>{if(swap)[u,v]=[v,u];return (2*v-e)*f(u)+(e-v)*g(u);}),[swap,l,mode,sn]]);
  }
 }
 
 for(const swap of [0,1]){
  const aa=swap?b:a,bb=swap?a:b,UU=swap?V:U,VV=swap?U:V;
  for(let h=0;h<=Math.min(Math.floor(H/bb)+5,aa-1);h++){
   const n=lowExact(aa,bb,h,H,UU,VV,E);if(n<=0)continue;
   const cap=(u,v,e)=>{
    if(u>h+2)return 0;
    const d2=Math.min(n,e-v);
    if(u===h+2)return 2*d2;
    return Math.min(n,v)+d2;
   };
   const min=Math.max(0,n*(aa-h)-cap(UU,VV,E));
   D.push([2*n*K-min,T.map(([u,v,e])=>2*n-(swap?cap(v,u,e):cap(u,v,e))),["low",swap,h,n,min]]);
  }
 }
 if(x>=145)D.push([9,T.map(([u,v,e])=>Number(u===8&&v===8&&e===8)),["matching-eight"]]);
 const S=T.map(([u,v])=>u+v);

 const atoms=D.map(([_,__,k],i)=>Array.isArray(k)&&typeof k[0]==="number"?[k[0],new Map([[i,1]])]:null),orig=D.length;
 function addJoint(axis,coeff,asCut){
  const g=new Map();
  for(let i=0;i<coeff.length;i++)if(coeff[i]&&atoms[i]?.[0]===axis){
   for(const [j,n] of atoms[i][1])g.set(j,checked((g.get(j)||0)+coeff[i]*n));
  }
  if(!g.size)return null;
  function score(n,d){
   let z=0;for(const [j,y] of g){
    const k=D[j][2];
    if(Array.isArray(k[1])){z+=y*k[1].filter(t=>n>=t).length;continue;}
    const [s,l,mode,sn]=k,on=Number(!!(mode&d));
    z+=y*(sn?d-on*Number(n<l):on*Number(n>=l));
   }return z;
  }
  const args=axis?[b,a,c,H,V,U,E]:[a,b,c,H,U,V,E];
  const G=shist(...args,n=>score(n,1),n=>score(n,2));
  if(G<-1e8)return [-Infinity,g];
  if(asCut){
   const X=T.map((_,i)=>Array.from(g,([j,k])=>k*D[j][1][i]).reduce((p,q)=>p+q,0));
   D.push([G,X,["joint",axis,Array.from(g)]]);atoms.push([axis,g]);
  }
  return [G,g];
 }
 let best=[1e9,[]];
 for(let loop=0;loop<4;loop++){
  let y=simplex(D.map(x=>x[1]),D.map(x=>x[0]),S);if(!y)break;
  const q=100000;
  let Y=Array.from(y,yi=>Math.max(0,Math.round(q*yi)));Y[0]=0;
  let net=Math.max(0,...S.map((s,i)=>q*s-D.reduce((j,[B,X],k)=>checked(j+Y[k]*X[i]),0)));
  let z=Y.reduce((s,v,k)=>checked(s+v*D[k][0]),K*net);
  const JH=[];
  for(let axis=0;axis<2;axis++){
   let a=addJoint(axis,Y,false);if(!a)continue;
   const sep=D.reduce((s,[B],i)=>atoms[i]?.[0]===axis?checked(s+Y[i]*B):s,0);
   if(a[0]===-Infinity)return [0,[],[]];
   if(a[0]>sep)throw Error("bad joint");
   z+=a[0]-sep;JH.push([axis,a[0],sep]);
  }
  let ans=x+U+V+Number(BigInt(checked(z))/BigInt(q));
  if(ans<best[0])best=[ans,Y.map((v,i)=>[D[i][2],v]).filter(([,v])=>v),[z,q,net,JH]];
  if(ans<=648)return best;
  if(!JH.some(([,a,b])=>a<b))break;
  let added=0;
  for(let [axis,G,sep] of JH)if(G<sep){
   let list=Y.map((t,i)=>atoms[i]?.[0]===axis?t:0), mx=Math.max(...list);
   let coeff=list.map(t=>Math.round(24*t/mx));
   if(addJoint(axis,coeff,true))added++;
  }
  if(!added)break;
 }
 return best;

}


function lowExact(aa,bb,h,H,UU,VV,E){
 const lo=Array.from({length:bb},(_,j)=>j<2*VV-E?UU-1:j<VV?UU-2:0);
 let room=H-lo.reduce((a,b)=>a+b,0);
 const costs=lo.map(v=>Math.max(0,h+1-v)).sort((a,b)=>a-b);
 let high=0;
 for(let i=0;i<bb&&costs[i]<=room;i++){room-=costs[i];high++;}
 return bb-high;
}


function refShapes(U,V,E){
 const pool=[];
 for(let L=1;L<=E;L++){
  for(let z=0;z<2;z++){
   if(L%2&&z===1)continue;
   let A=Math.floor((L+2-z)/2),B=L+1-A;
   if(A<=U&&B<=V)pool.push([A,B,L,z,0]);
  }
  if(L>=4&&L%2===0&&L/2<=Math.min(U,V))pool.push([L/2,L/2,L,0,1]);
 }
 let all=[],S=[];
 function rec(a,b,e,i){
  if(!e){if(!a&&!b)all.push(S.slice());return;}
  for(let j=i;j<pool.length;j++){
   let [A,B,L]=pool[j];if(A>a||B>b||L>e)continue;
   S.push(pool[j]);rec(a-A,b-B,e-L,j);S.pop();
  }
 }
 rec(U,V,E,0);return all;
}
function makeRef(U,V,S){
 const R=Array(U).fill(0),C=Array(V).fill(0);let a=0,b=0;
 for(let [A,B,L,z,cy] of S){
  let R0=a,C0=b,P=[];for(let i=0;i<(cy?L:L+1);i++)if((i+z)%2===0)P.push([0,a++]);else P.push([1,b++]);
  if(a-R0!==A||b-C0!==B)throw Error("ref shape");
  for(let j=0;j<L;j++){
   let x=P[j],y=P[(j+1)%P.length];if(x[0])[x,y]=[y,x];
   R[x[1]]|=1<<y[1];C[y[1]]|=1<<x[1];
  }
 }
 return [R,C];
}
const pc=Array(1<<12).fill(0);for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
function profileRef(U,V,S){
 const [R,C]=makeRef(U,V,S),A=[],B=[];
 for(let j=0;j<1<<V;j++){
  let a=0,b=0;for(let r=0;r<U;r++){let n=pc[R[r]&j];if(!n)a|=1<<r;else if(n===1)b|=1<<r;}
  A.push([a,b]);
 }
 for(let i=0;i<1<<U;i++){
  let a=0,b=0;for(let c=0;c<V;c++){let n=pc[C[c]&i];if(!n)a|=1<<c;else if(n===1)b|=1<<c;}
  B.push([a,b]);
 }
 let set=new Map();
 for(let i=0;i<1<<U;i++)for(let j=0;j<1<<V;j++){
  let r=pc[i],s=pc[j],r0=pc[A[j][0]&i],r1=pc[A[j][1]&i],s0=pc[B[i][0]&j],s1=pc[B[i][1]&j],e=(r-r0)*2-r1;
  let k=(((((r*16+s)*16+r0)*16+r1)*16+s0)*16+s1);
  if(!set.has(k))set.set(k,[r,s,e,r0,r1,s0,s1]);
 }
 return [...set.values()];
}
const refMemo=new Map();
function refinedTypes(w,original,S){
 let [a,b,c,x,U,V,E,J]=w,H=a*b-x,P=refMemo.get(JSON.stringify(S))??profileRef(U,V,S),types=[];refMemo.set(JSON.stringify(S),P);
 const by=Array.from({length:(U+1)*(V+1)},()=>[]);
 for(let z of P)by[z[0]*(V+1)+z[1]].push(z);
 for(let [u,v,e,zOld] of original){
  let best=1e9,rs=0;
  outer:for(let r=Math.max(0,u+U-a);r<=Math.min(U,u);r++)for(let s=Math.max(0,v+V-b);s<=Math.min(V,v);s++){
   let p=u-r,q=v-s;
   for(let [,,,r0,r1,s0,s1] of by[r*(V+1)+s]){
    let z=2*(r-r0)-r1;
    if(z<zOld||z>e||z>=best||rs>0&&z===best)continue;
    const h=u*v-e,common=r*s-z;
    if(J+h-common>H)continue;
    let xCap=Math.min(2*q,r0*Math.min(2,q)+r1*Math.min(1,q)),yCap=Math.min(2*p,s0*Math.min(2,p)+s1*Math.min(1,p));
    for(let X=r0;X<=Math.min(xCap,e-z);X++)for(let Y=s0;Y<=Math.min(yCap,e-z-X);Y++){
     let Z=e-z-X-Y;
     if(Z>=Math.max(0,p-Y,q-X)&&Z<=Math.min(p*q,2*p-Y,2*q-X)){
      best=z;rs++;if(best===zOld)break outer;
     }
    }
   }
  }
  if(best<1e9)types.push([u,v,e,best]);
 }
 return types;
}

const records48=[[142,8,9,11,61],[143,8,9,10,62],[143,8,9,11,61],[143,8,9,12,60],[144,8,9,11,61],[144,8,9,12,60],[145,8,9,12,60],[146,8,9,13,59],[146,8,9,14,58],[146,8,9,15,57],[146,8,9,16,56],[147,8,9,10,62],[147,8,9,11,61],[147,8,9,12,60],[147,8,9,14,58],[147,8,9,15,57],[147,8,9,16,56],[148,7,10,13,57],[148,7,10,14,56],[148,8,9,11,61],[148,8,9,12,60],[148,8,9,13,59],[148,8,9,15,57],[148,8,9,16,56],[148,9,8,16,56],[149,7,10,14,56],[149,8,9,11,61],[149,8,9,12,60],[149,8,9,13,59],[149,8,9,14,58],[149,8,9,15,57],[149,8,9,16,56],[150,7,10,12,58],[150,7,10,13,57],[150,8,9,12,60],[150,8,9,13,59],[150,8,9,14,58],[150,9,8,12,60],[151,7,10,13,57],[151,7,10,14,56],[151,8,9,11,61],[151,8,9,12,60],[151,8,9,13,59],[151,8,9,14,58],[152,7,10,14,56],[152,8,9,12,60],[152,8,9,13,59],[152,8,9,14,58]];
const expect=[645,637,642,647,639,644,641,643,644,646,646,632,633,636,643,645,648,644,644,634,635,637,645,647,644,646,632,636,637,639,642,645,639,640,634,638,639,631,641,643,625,630,636,641,643,624,632,638];
const seen=[];
for(const r of records48){
 const w=[15,16,31,...r],S=refShapes(...w.slice(4,7)),base=dual(w,648,true),M=new Map();
 for(const shape of S)for(const t of refinedTypes(w,base,shape)){
  const k=t.slice(0,3).join(",");
  if(!M.has(k)||M.get(k)[3]>t[3])M.set(k,t);
 }
 seen.push(LP(w,[...M.values()])[0]);
}
if(String(seen)!==String(expect)||Math.max(...seen)!==648)throw Error(seen);
console.log({records:seen.length,max:Math.max(...seen),seen});

```
