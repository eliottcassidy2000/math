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
   for(let j=0;j+h<=H;j++)if(A[j]>-1e8)B[j+h]=Math.max(B[j+h],A[j]+gain);
  }A=B;
 }return A[H];
}
function signed(w,goal=648){
 const [a,b,c,x,U,V,E,J]=w,H=a*b-x,K=c-1,B=2*x-E;
 const T=dual(w,goal,true);let best=1e9;
 const W=[[]];for(let l=4;l<=9;l++)for(let s of [-1,1])for(let d of [1,2,3])W.push([l,s,d]);
 const info=W.map(([l,s,d])=>{
  const q=n=>s===1?+(n>=l):-Number(n<l),f=d&1?q:()=>0,g=d&2?q:()=>0;
  const ca=shist(a,b,c,H,U,V,E,f,g),cb=shist(b,a,c,H,V,U,E,f,g);
  const ma=T.map(([u,v,e])=>f(u)*(2*v-e)+g(u)*(e-v)),mb=T.map(([u,v,e])=>f(v)*(2*u-e)+g(v)*(e-u));
  return [ca,cb,ma,mb,l,s,d];});
 const options=[0,1,2,3,4,6,8], lOpt=[0,1,2,4,8,16];let picked=null;
 function evalAt(i,j,p,q,l){
  const A=info[i],D=info[j],R=Array(2*a+1).fill(-1e9);
  if((p&&A[0]<-1e8)||(q&&D[1]<-1e8))return 0;
  for(let k=0;k<T.length;k++){const [u,v,e,z]=T[k];R[e]=Math.max(R[e],4*(u+v)-p*A[2][k]-q*D[3][k]-l*z);}
  let v=x+U+V+Math.floor((p*A[0]+q*D[1]+l*E+upperHull(K,B,R))/4);
  if(v<best){best=v;picked=[i,j,p,q,l];}return v;
 }
 let cand=[];
 for(let i=1;i<info.length;i++)for(let j of [0,1]){
  let mm=1e9;
  for(const p of options.slice(1))for(const l of [0,2,4,8]){
   const z=j?evalAt(0,i,0,p,l):evalAt(i,0,p,0,l);if(z<=goal)return [z,picked];mm=Math.min(mm,z);
  }cand.push([mm,i,j]);
 }
 let r=cand.filter(x=>!x[2]).sort((a,b)=>a[0]-b[0]).slice(0,7), t=cand.filter(x=>x[2]).sort((a,b)=>a[0]-b[0]).slice(0,7);
 for(let [,i] of r)for(let [,j] of t)for(let p of [1,2,4,6])for(let q of [1,2,4,6])for(let l of lOpt)if(evalAt(i,j,p,q,l)<=goal)return [best,picked];
 return [best,picked];
}

function combined(w,goal=648){
 let [a,b,c,x,U,V,E,J]=w,H=a*b-x,K=c-1,B=2*x-E,T=dual(w,goal,true);
 let best=[1e9];
 for(let L of [[5,7],[6,8],[7],[5],[6],[7,9],[5,7,9],[]]){
   const f=n=>L.filter(k=>n>=k).length;
   for(let swap0 of [0,1]){
    const G=swap0?hist(b,a,c,H,V,U,E,f):hist(a,b,c,H,U,V,E,f);
    let P=T.map(([u,v,e])=>swap0?u*f(v):v*f(u));
    let opts=[[0,0,0,0]];
    for(let k=4;k<=9;k++)for(let sign of [-1,1])for(let mode of [1,2,3])for(let swap of [0,1])opts.push([k,sign,mode,swap]);
    for(let [k,sign,mode,swap] of opts){
     const q=n=>sign===1?+(n>=k):-Number(n<k), f1=mode&1?q:()=>0,f2=mode&2?q:()=>0;
     const G2=swap?shist(b,a,c,H,V,U,E,f1,f2):shist(a,b,c,H,U,V,E,f1,f2);
     let R=T.map(([u,v,e])=>{if(swap)[u,v]=[v,u];return f1(u)*(2*v-e)+f2(u)*(e-v);});
     for(let mul of k?[1,2,3,4,6,8,12]:[0])for(let p of [1,2,3,4,5,6,8,12])for(let l of [0,1,2,3,4,6,8,12]){
      let A=Array(2*a+1).fill(-1e9);
      for(let i=0;i<T.length;i++){let [u,v,e,z]=T[i];A[e]=Math.max(A[e],12*(u+v)-p*P[i]-mul*R[i]-l*z);}
      let F=x+U+V+Math.floor((p*G+mul*G2+l*E+upperHull(K,B,A))/12);
      if(F<best[0])best=[F,L,swap0,k,sign,mode,swap,mul,p,l,G,G2];if(F<=goal)return best;
     }
    }
   }
 }
 return best;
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
function LP(w,shapeTypes=null,active=-1,discard=-1,mins=[0,0]){
 const [a,b,c,x,U,V,E,J]=w,H=a*b-x,T=(shapeTypes??dual(w,648,true)).filter((_,i)=>i!==discard),K=c-1;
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
 if(a*b-x<=95)D.push([9,T.map(([u,v,e])=>Number(u===8&&v===8&&e===8)),["matching-eight"]]);
 
 for(let swap of [0,1]){
 const aa=swap?b:a,bb=swap?a:b,UU=swap?V:U,VV=swap?U:V;
 for(let n=1;n<=bb;n++){
 const [bounds,L,S0]=lowJoint(aa,bb,n,H,UU,VV,E);
 if(!bounds.length)return [0,[]];
 const h=bounds.at(-1)[0], s=Math.max(...bounds.map(x=>x[1]));
 const cap=(u,v,e)=>Math.min(e,capJoint(n,bounds,L,S0,u,v,e));
 const ref=cap(UU,VV,E),min=Math.max(0,n*aa-s-ref);
 const out=(2*x-E)-2*(n*aa-s)+ref;
 if(out<0||2*n*K<min)return [0,[]];
 const C=T.map(([u,v,e])=>swap?cap(v,u,e):cap(u,v,e));
 D.push([2*n*K-min,C.map(z=>2*n-z),["set",swap,n,h,s,min]]);
 D.push([out,T.map(([u,v,e],i)=>Math.max(0,e-C[i])),["set",swap,n,h,s,min,"out"]]);
 }
 }
 const pair=chordCuts(w,T,D,active,mins);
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

function lowExact(aa,bb,h,H,UU,VV,E){
 const lo=Array.from({length:bb},(_,j)=>j<2*VV-E?UU-1:j<VV?UU-2:0);
 let room=H-lo.reduce((a,b)=>a+b,0);
 const costs=lo.map(v=>Math.max(0,h+1-v)).sort((a,b)=>a-b);
 let high=0;
 for(let i=0;i<bb&&costs[i]<=room;i++){room-=costs[i];high++;}
 return bb-high;
}

function LPlean(w){
 const [a,b,c,x,U,V,E]=w,H=a*b-x,T=dual(w,648,true),K=c-1;
 const D=[[K,T.map(()=>1),"count"],[2*x-E,T.map(k=>k[2]),"edges"],[E,T.map(k=>k[3]),"repeat"]];
 for(const swap of [0,1]){
  const aa=swap?b:a,bb=swap?a:b,UU=swap?V:U,VV=swap?U:V;
  for(let h=0;h<=Math.min(Math.floor(H/bb)+5,aa-1);h++){
   const n=lowExact(aa,bb,h,H,UU,VV,E);if(n<=0)continue;
   const cap=(u,v,e)=>{
    if(u>h+2)return 0;const d2=Math.min(n,e-v);
    if(u===h+2)return 2*d2;
    return Math.min(n,v)+d2;
   };
   const min=Math.max(0,n*(aa-h)-cap(UU,VV,E));
   D.push([2*n*K-min,T.map(([u,v,e])=>2*n-(swap?cap(v,u,e):cap(u,v,e))),["low",swap,h,n,min]]);
  }
 }
 
 for(let swap of [0,1]){
 const aa=swap?b:a,bb=swap?a:b,UU=swap?V:U,VV=swap?U:V;
 for(let n=1;n<=bb;n++){
 const [bounds,L,S0]=lowJoint(aa,bb,n,H,UU,VV,E);
 if(!bounds.length)return [0,[]];
 const h=bounds.at(-1)[0], s=Math.max(...bounds.map(x=>x[1]));
 const cap=(u,v,e)=>Math.min(e,capJoint(n,bounds,L,S0,u,v,e));
 const ref=cap(UU,VV,E),min=Math.max(0,n*aa-s-ref);
 const out=(2*x-E)-2*(n*aa-s)+ref;
 if(out<0||2*n*K<min)return [0,[]];
 const C=T.map(([u,v,e])=>swap?cap(v,u,e):cap(u,v,e));
 D.push([2*n*K-min,C.map(z=>2*n-z),["set",swap,n,h,s,min]]);
 D.push([out,T.map(([u,v,e],i)=>Math.max(0,e-C[i])),["set",swap,n,h,s,min,"out"]]);
 }
 }
 const S=T.map(([u,v])=>u+v);
 const y=simplex(D.map(x=>x[1]),D.map(x=>x[0]),S);if(!y)return [1e9,[]];
 const q=100000,Y=Array.from(y,yi=>Math.max(0,Math.round(q*yi)));Y[0]=0;
 const net=Math.max(0,...S.map((s,i)=>q*s-D.reduce((j,[B,X],k)=>j+Y[k]*X[i],0)));
 const z=Y.reduce((s,v,k)=>s+v*D[k][0],K*net);
 return [x+U+V+Math.floor(z/q),Y.map((v,i)=>[D[i][2],v]).filter(([,v])=>v)];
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
function lowJoint(aa,bb,n,H,UU,VV,E){
 const L=Array.from({length:bb},(_,j)=>j<2*VV-E?UU-1:j<VV?UU-2:0).sort((a,b)=>a-b);
 const bounds=[], first=L.slice(0,n-1).reduce((x,y)=>x+y,0);
 for(let h=L[n-1];h<=aa;h++){
  const tail=L.slice(n).reduce((x,y)=>x+Math.max(h,y),0);
  if(first+h+tail<=H)bounds.push([h,Math.min(n*h,H-tail)]);
 }
 return [bounds,L.slice(0,n),L.slice(0,n).reduce((x,y)=>x+y,0)];
}

const CAPBANK=new WeakMap();
function capJoint(n,bounds,L,S0,u,v,e){
 let all=CAPBANK.get(bounds);if(!all){all=new Map();CAPBANK.set(bounds,all);}
 let C=all.get(u);
 if(!C){
  let S1=-1,S2=-1;
  for(let [h,S] of bounds){if(h>=u-1)S1=Math.max(S1,S);if(h>=u-2)S2=Math.max(S2,S);}
  const A=[0],B=[0];for(let i=0;i<n;i++){A.push(A.at(-1)+Math.max(0,u-1-L[i]));B.push(B.at(-1)+Math.max(0,u-2-L[i]));}
  C=[S1,S2,A,B];all.set(u,C);
 }
 let [S1,S2,A,B]=C,ans=0;
 for(let j=0;j<=Math.min(n,e-v);j++){
  if(S0+B[n]-B[n-j]<=S2)ans=Math.max(ans,2*j);
  if(S1<S0)continue;
  let l=0,h=Math.min(n-j,2*v-e)+1;
  while(l+1<h){
   let q=(l+h)>>1,x=S0+A[n]-A[n-q]+B[n-q]-B[n-q-j];
   if(x<=S1)l=q;else h=q;
  }
  if(l)ans=Math.max(ans,2*j+l);
 }
 return ans;
}
function linkOverlap(a,b,H,A,B,mins=[0,0]){
 let [u,v,e]=A,[U,V,E]=B,J=U*V-E,h=u*v-e, best=1e9;
 for(let r=Math.max(0,u+U-a);r<=Math.min(U,u);r++)for(let s=Math.max(0,v+V-b);s<=Math.min(v,V);s++){
  const i=U-r,j=V-s,k=u-r,l=v-s;
  const loss=(n,N,F)=>n+Math.min(n,F-N);
  let z=Math.max(0,E-loss(i,U,E)-loss(j,V,E),e-loss(k,u,e)-loss(l,v,e),e-(u*v-r*s),E-(U*V-r*s));
  const ro=a-u-U+r,co=b-v-V+s;
  const extra=Math.max(mins[0]*ro,mins[1]*co,mins[0]*ro+mins[1]*co-ro*co);
  if(z>Math.min(e,E)||r*s-z+H-extra<J+h)continue;
  best=Math.min(best,z);
 }
 return best;
}

function chordCuts(w,T,D,active=-1,mins=[0,0]){
 const [a,b,c,x,U,V,E]=w,H=a*b-x,K=c-1,B=2*x-E,N=T.length, Z=Array.from({length:N},()=>Array(N).fill(0)),u=[];
 for(let i=0;i<N;i++)for(let j=0;j<=i;j++)Z[i][j]=Z[j][i]=linkOverlap(a,b,H,T[i],T[j],mins);
 for(let i=0;i<N;i++){
  const cap=T[i][2]-T[i][3],z=Math.min(Z[i][i],cap+1);
  u.push(z>0?1+Math.floor(cap/z):K);
  if(u[i]<K)D.push([u[i],T.map((_,j)=>Number(i===j)),["paircap",i,u[i]]]);
 }
 let gains=[];
 for(let i=0;i<N;i++){
  const C=T[i][2]-T[i][3],z=Math.min(Z[i][i],C+1),U=u[i];
  const A=Z[i].map((w,j)=>i===j?0:Math.min(w,C+1));
  if(i===active){
   D.push([K-1,T.map((_,j)=>Number(i!==j)),["present",i]]);
   D.push([C+z,A.map((v,j)=>i===j?z:v),["active",i]]);
  }
  if(!A.some(x=>x))continue;
  let R=Array(2*a+1).fill(-1e9);for(let j=0;j<N;j++)if(j!==i){let e=T[j][2];R[e]=Math.max(R[e],A[j]);}
  let M=Math.max(C+z,upperHull(K,B,R));
  if(M<=C&&z===0)continue;
  const q=M-(C+z-z*U);
  D.push([U*M,A.map((v,j)=>i===j?q:U*v),["chord",i,U,M]]);
  gains.push([i,M-C,z,A.filter(Boolean).length]);
 }
 return [Z,u,gains];
}
function LPData(w,shapeTypes=null,active=-1,discard=-1){
 const [a,b,c,x,U,V,E,J]=w,H=a*b-x,T=(shapeTypes??dual(w,648,true)).filter((_,i)=>i!==discard),K=c-1;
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
   const B=shist(...A,f,g);if(B<0)return null;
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
 if(a*b-x<=95)D.push([9,T.map(([u,v,e])=>Number(u===8&&v===8&&e===8)),["matching-eight"]]);
 
 for(let swap of [0,1]){
 const aa=swap?b:a,bb=swap?a:b,UU=swap?V:U,VV=swap?U:V;
 for(let n=1;n<=bb;n++){
 const [bounds,L,S0]=lowJoint(aa,bb,n,H,UU,VV,E);
 if(!bounds.length)return null;
 const h=bounds.at(-1)[0], s=Math.max(...bounds.map(x=>x[1]));
 const cap=(u,v,e)=>Math.min(e,capJoint(n,bounds,L,S0,u,v,e));
 const ref=cap(UU,VV,E),min=Math.max(0,n*aa-s-ref);
 const out=(2*x-E)-2*(n*aa-s)+ref;
 if(out<0||2*n*K<min)return null;
 const C=T.map(([u,v,e])=>swap?cap(v,u,e):cap(u,v,e));
 D.push([2*n*K-min,C.map(z=>2*n-z),["set",swap,n,h,s,min]]);
 D.push([out,T.map(([u,v,e],i)=>Math.max(0,e-C[i])),["set",swap,n,h,s,min,"out"]]);
 }
 }
 const pair=chordCuts(w,T,D,active);
 const S=T.map(([u,v])=>u+v);

return [D,S,T];}
function budgetCert(D,S,K){
 let y=simplex(D.map(x=>x[1]),D.map(x=>x[0]),S);if(!y)return 1e9;
 const q=100000,Y=Array.from(y,v=>Math.max(0,Math.round(q*v)));Y[0]=0;
 const net=Math.max(0,...S.map((s,i)=>q*s-D.reduce((j,[B,X],k)=>j+Y[k]*X[i],0)));
 return Math.floor(Y.reduce((s,v,k)=>s+v*D[k][0],K*net)/q);
}

function deriveMin(w,T){
 const data=LPData(w,T);if(!data)return null;
 const [D,S,types]=data,[a,b,c,x,U,V,E]=w,K=c-1;
 const mins=[],proof=[];
 for(let side=0;side<2;side++){
  let B=(side?a:b),V0=(side?U:V),min=0;
  for(let h=0;h<=Math.min(9,B-1);h++){
   let need=B-h-(h>=V0-2?2:0);
   const cap=types.map(([u,v,e])=>{
    if(side)[u,v]=[v,u];
    if(v<=h+2&&e>u)return 2;if(u&&v<=h+1)return 1;return 0;
   });
   const val=x+U+V+budgetCert(D.concat([[2*K-need,cap.map(v=>2-v),"single"]]),S,K);
   if(val>648)break;
   proof.push([side,h,val]);min=h+1;
  }
  mins.push(min);
 }
 return [mins,proof];
}
function minType(w,T,mins){
 const [a,b,c,x,U,V,E]=w,H=a*b-x,[l,m]=mins;
 if(a*l>H||b*m>H)return [];
 const D=[];
 for(let [u,v,e,z] of T){
  const r=a-u,s=b-v,extra=Math.max(l*r,m*s,l*r+m*s-r*s);
  if(u*v-e+extra>H)continue;
  const rr=linkOverlap(a,b,H,[u,v,e],[U,V,E],mins);
  if(rr>e||rr>E)continue;
  D.push([u,v,e,Math.max(z,rr)]);
 }
 return D;
}

function LPleanPlain(w){
 const [a,b,c,x,U,V,E]=w,H=a*b-x,T=dual(w,648,true),K=c-1;
 const D=[[K,T.map(()=>1),"count"],[2*x-E,T.map(k=>k[2]),"edges"],[E,T.map(k=>k[3]),"repeat"]];
 for(const swap of [0,1]){
  const aa=swap?b:a,bb=swap?a:b,UU=swap?V:U,VV=swap?U:V;
  for(let h=0;h<=Math.min(Math.floor(H/bb)+5,aa-1);h++){
   const n=lowExact(aa,bb,h,H,UU,VV,E);if(n<=0)continue;
   const cap=(u,v,e)=>{
    if(u>h+2)return 0;const d2=Math.min(n,e-v);
    if(u===h+2)return 2*d2;
    return Math.min(n,v)+d2;
   };
   const min=Math.max(0,n*(aa-h)-cap(UU,VV,E));
   D.push([2*n*K-min,T.map(([u,v,e])=>2*n-(swap?cap(v,u,e):cap(u,v,e))),["low",swap,h,n,min]]);
  }
 }
 const S=T.map(([u,v])=>u+v);
 const y=simplex(D.map(x=>x[1]),D.map(x=>x[0]),S);if(!y)return [1e9,[]];
 const q=100000,Y=Array.from(y,yi=>Math.max(0,Math.round(q*yi)));Y[0]=0;
 const net=Math.max(0,...S.map((s,i)=>q*s-D.reduce((j,[B,X],k)=>j+Y[k]*X[i],0)));
 const z=Y.reduce((s,v,k)=>s+v*D[k][0],K*net);
 return [x+U+V+Math.floor(z/q),Y.map((v,i)=>[D[i][2],v]).filter(([,v])=>v)];
}



const T=oneThreshold.toString();
const F=Array.from({length:7},(_,i)=>{
 const t=i+2;return Function("upperHull","return "+T.replace("h<3","h<"+(t-2))
 .replace("h===3","h==="+(t-2)).replace("u>=5","u>="+t))(upperHull);
});
anchored(14,18,30,648);
const records0=records.filter(w=>{
 const [a,b,c,x,U,V,E,J]=w;
 return F.every(fn=>fn(w)>648&&fn([b,a,c,x,V,U,E,J])>648);
});
const lead=records0.filter(w=>LPleanPlain(w)[0]>648);
const second=lead.filter(w=>LPlean(w)[0]>648);
const last=second.filter(w=>LP(w)[0]>648);
if(JSON.stringify([records0.length,lead.length,second.length,last])!=="[7056,697,3,[[14,18,30,150,7,10,10,60]]]")throw Error("record census");
const w=last[0],types=dual(w,648,true),[mins,proof]=deriveMin(w,types);
if(String(mins)!=="6,5")throw Error(proof);
const v=LP(w,minType(w,types,mins),-1,-1,mins);
if(v[0]!==548)throw Error(v);
console.log({conditionalCap:v[0],mins,proof});
