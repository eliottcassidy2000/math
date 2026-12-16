# A common hole histogram tightens the size-31 square-board neighbor

The [exact LP census](https://github.com/eliottcassidy2000/math/blob/6c21a5ab40fca34cfb7a06d7d2245d65e16b44a5/research/erdos600-order62-size31-final-two-page-lp-census.md) leaves 404 reference records at (15,16,31), with cap 666. Keeping the same hole histogram under all scores of one orientation, and charging mandatory coverage in the low-hole rows or columns, lowers this to **259 records and upper bound 662**. This is a finite upper screen, not a realization or an exclusion of the page.

## Two common-frame repairs

A board with H holes in b columns has at least n=b−floor(H/(h+1)) columns with at most h holes. These n columns have at least n(a−h) actual edges that must be used. A link of type (u,v,e) can supply none if u>h+2; if u=h+2 it can supply only degree-two columns; at smaller u it can supply at most min(n,v)+min(n,e−v). Subtract the reference's maximum contribution and demand the remainder from ordinary heads. The complementary charge 2n minus the maximum contribution is nonnegative and has a shared upper cap. Transpose for the analogous row demand.

The several different monotone histogram scores in each orientation have separate caps in the original LP, but they act on the **same** physical list of holes. For any proposed nonnegative price vector, combine its degree-one and degree-two scores *before* maximizing the histogram. This replaces the sum of independently optimized caps by a single exact dynamic-program cap. Any number of additional positive weighted mixtures of the original scores can be used as valid cutting planes in the candidate-price LP. A floating pivot merely proposes prices; the final certificate uses nonnegative integers, multiplies actual budget caps, and recomputes the largest residual score on all link types.

The successive counts are 4352 after the single-axis cuts, 404 after the previously published LP, 382 after the mandatory low-hole subsets, 266 after optimizing the same histogram for the chosen prices, and 259 after at most three further mixture suggestions. The surviving relaxed upper bound is 662.

## Replay

Take the definitions from the [size-32 verifier](https://github.com/eliottcassidy2000/math/blob/a002004e161acf040918b01521e92b00f5f93efb/research/erdos600-order62-size32-mandatory-coverage.md) through `dual` and the code from the [simultaneous-coverage note](https://github.com/eliottcassidy2000/math/blob/73e9e10e99dca8beed7c1bbf2449b044b3a0bc30/research/erdos600-order62-13-18-31-simultaneous-budget.md) through the declaration of `F` (before its final test driver). Then append:

```js
function LPlow(w){
 const [a,b,c,x,U,V,E,J]=w,H=a*b-x,T=dual(w,648,true),K=c-1;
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
  for(let h=Math.floor(H/bb);h<=Math.min(Math.floor(H/bb)+4,aa-1);h++){
   const n=bb-Math.floor(H/(h+1));if(n<=0)continue;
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
 const S=T.map(([u,v])=>u+v);
 let y=simplex(D.map(x=>x[1]),D.map(x=>x[0]),S);if(!y)return [1e9,[]];
 const q=100000;
 let Y=Array.from(y,yi=>Math.max(0,Math.round(q*yi)));Y[0]=0;
 let net=Math.max(0,...S.map((s,i)=>q*s-D.reduce((j,[B,X],k)=>j+Y[k]*X[i],0)));
 let z=Y.reduce((s,v,k)=>s+v*D[k][0],K*net);
 return [x+U+V+Math.floor(z/q),Y.map((v,i)=>[D[i][2],v]).filter(([,v])=>v),[z,q,net],T.map((t,i)=>[t,q*S[i]-D.reduce((j,[B,X],k)=>j+Y[k]*X[i],0)]).filter(([t,v])=>v>=net-Math.max(0,z-q*(649-x-U-V)))];
}

function LPjoint(w){
 const [a,b,c,x,U,V,E,J]=w,H=a*b-x,T=dual(w,648,true),K=c-1;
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
  for(let h=Math.floor(H/bb);h<=Math.min(Math.floor(H/bb)+4,aa-1);h++){
   const n=bb-Math.floor(H/(h+1));if(n<=0)continue;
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
 const S=T.map(([u,v])=>u+v);
 let y=simplex(D.map(x=>x[1]),D.map(x=>x[0]),S);if(!y)return [1e9,[]];
 const q=100000;
 let Y=Array.from(y,yi=>Math.max(0,Math.round(q*yi)));Y[0]=0;
 let net=Math.max(0,...S.map((s,i)=>q*s-D.reduce((j,[B,X],k)=>j+Y[k]*X[i],0)));
 
 let z=Y.reduce((s,v,k)=>s+v*D[k][0],K*net);
 const JH=[];
 for(const swap of [0,1]){
  const list=D.map(([_,__,k],i)=>[k,Y[i],i]).filter(([k,y])=>Array.isArray(k)&&k[0]===swap&&y);
  if(!list.length)continue;
  function f(n,d){
   let zz=0;
   for(const [k,y] of list){
    if(Array.isArray(k[1])){zz+=y*k[1].filter(t=>n>=t).length;continue;}
    const [s,l,mode,sn]=k,on=Number(!!(mode&d));
    zz+=y*(sn?d-on*Number(n<l):on*Number(n>=l));
   }
   return zz;
  }
  const args=swap?[b,a,c,H,V,U,E]:[a,b,c,H,U,V,E];
  const joint=shist(...args,n=>f(n,1),n=>f(n,2));
  const separate=list.reduce((s,[k,y,i])=>s+y*D[i][0],0);
  if(joint<-1e8)return [0,[],[]];
  if(joint>separate)throw Error("joint bud");
  JH.push([swap,joint,separate]);
  z+=joint-separate;
 }

 return [x+U+V+Math.floor(z/q),Y.map((v,i)=>[D[i][2],v]).filter(([,v])=>v),[z,q,net,JH],T.map((t,i)=>[t,q*S[i]-D.reduce((j,[B,X],k)=>j+Y[k]*X[i],0)]).filter(([t,v])=>v>=net-Math.max(0,z-q*(649-x-U-V)))];
}

function LPiter(w){
 const [a,b,c,x,U,V,E,J]=w,H=a*b-x,T=dual(w,648,true),K=c-1;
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
  for(let h=Math.floor(H/bb);h<=Math.min(Math.floor(H/bb)+4,aa-1);h++){
   const n=bb-Math.floor(H/(h+1));if(n<=0)continue;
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
 const S=T.map(([u,v])=>u+v);

 const atoms=D.map(([_,__,k],i)=>Array.isArray(k)&&typeof k[0]==="number"?[k[0],new Map([[i,1]])]:null),orig=D.length;
 function addJoint(axis,coeff,asCut){
  const g=new Map();
  for(let i=0;i<coeff.length;i++)if(coeff[i]&&atoms[i]?.[0]===axis){
   for(const [j,n] of atoms[i][1])g.set(j,(g.get(j)||0)+coeff[i]*n);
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
  let net=Math.max(0,...S.map((s,i)=>q*s-D.reduce((j,[B,X],k)=>j+Y[k]*X[i],0)));
  let z=Y.reduce((s,v,k)=>s+v*D[k][0],K*net);
  const JH=[];
  for(let axis=0;axis<2;axis++){
   let a=addJoint(axis,Y,false);if(!a)continue;
   const sep=D.reduce((s,[B],i)=>atoms[i]?.[0]===axis?s+Y[i]*B:s,0);
   if(a[0]===-Infinity)return [0,[],[]];
   if(a[0]>sep)throw Error("bad joint");
   z+=a[0]-sep;JH.push([axis,a[0],sep]);
  }
  let ans=x+U+V+Math.floor(z/q);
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

records.length=0;anchored(15,16,31,648);
const K=records.filter(w=>{const [a,b,c,x,U,V,E,J]=w;
 return F.every(fn=>fn(w)>648&&fn([b,a,c,x,V,U,E,J])>648);
});
const A=K.filter(w=>LP(w)[0]>648),B=A.filter(w=>LPlow(w)[0]>648);
const C=B.filter(w=>LPjoint(w)[0]>648);
const W=C.map(w=>[w,LPiter(w)[0]]).filter(x=>x[1]>648);
const counts=[K.length,A.length,B.length,C.length,W.length,Math.max(...W.map(x=>x[1]))];
if(String(counts)!=="4352,404,382,266,259,662")throw Error(counts);
output(counts);

```
