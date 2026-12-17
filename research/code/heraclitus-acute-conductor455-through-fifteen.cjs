'use strict';
const gcd=(a,b)=>b?gcd(b,a%b):a;
const combos=n=>{const a=[];for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)a.push([0,i,j]);return a};
const cos2=[[2,0],[0,1],[1,0],[0,0],[-1,0],[0,-1],[-2,0],[0,-1],[-1,0],[0,0],[1,0],[0,1]];
function sign(a,b){if(!a)return Math.sign(b);if(!b||a*b>0)return Math.sign(a);return Math.sign(a)*Math.sign(a*a-3*b*b)}
const pats=[];for(let x=0;x<3;x++)for(let y=0;y<3;y++)for(let z=0;z<3;z++)if(new Set([x,y,z]).size===3&&x!==0){
const p=[x,y,z],E=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(p[i]!==j)E.push([i,j]);const c=E.map(([i,j])=>i+j===0?1:0);while(c.includes(0))for(let i=0;i<6;i++)if(c[i])for(let j=0;j<6;j++)if(i!==j&&(E[i][0]===E[j][0]||E[i][1]===E[j][1]))c[j]=-c[i];pats.push([E,c])}
for(const [u,v,w] of [[4,6,12],[4,12,6],[6,12,4]]){let strict=0,boundary=0,negative=0;
for(const A of combos(u))for(const B of combos(v))for(const [E,C] of pats)for(let g=1;g<w;g++)if(gcd(g,w)===1){let lo=1;
for(let s=1;s<u&&lo>=0;s++)for(let t=1;t<v&&lo>=0;t++)for(let k=1;k<w&&lo>=0;k++){
let a=0,b=0;for(let m=0;m<6;m++){const [i,j]=E[m],p=(s*A[i]*(12/u)+t*B[j]*(12/v))%12,p1=(p+k*g*(12/w))%12;a+=C[m]*(cos2[p][0]-cos2[p1][0]);b+=C[m]*(cos2[p][1]-cos2[p1][1])}lo=Math.min(lo,sign(a,b))}
if(lo>0)strict++;else if(lo===0)boundary++;else negative++;}
console.log(JSON.stringify({u,v,w,strict,boundary,negative}));}

const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[0],-a[1]], sub=(a,b)=>plus(a,neg(b)), mul2=(a,b)=>[a[0]*b[0]+3*a[1]*b[1],a[0]*b[1]+a[1]*b[0]],sg=a=>sign(a[0],a[1]), R=(a,b)=>sub(cos2[(a%12+12)%12],cos2[(b%12+12)%12]);
const idx=(N,i,j,k)=>i*12/N[0]+j*12/N[1]+k*12/N[2];
function test14(N,L,C){
 for(let s=1;s<N[0];s++)for(let t=1;t<N[1];t++)for(let h=1;h<N[2];h++){
  let out=[0,0];for(let z=0;z<27;z++)if(C[z]){let i=Math.floor(z/9),j=Math.floor(z/3)%3,k=z%3;const a=cos2[idx(N,s*L[0][i],t*L[1][j],h*L[2][k])%12];out=plus(out,[C[z]*a[0],C[z]*a[1]])}
  if(sg(out)<=0)return false
 }return true
}
const N=[4,6,12], rect=[];
for(let a=0;a<3;a++)for(let b=0;b<3;b++){const ij=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==a&&j!==b)ij.push(3*i+j);rect.push(ij)}
let vv=0,found=null;
outer:for(const L0 of combos(4))for(const L1 of combos(6))for(const L2 of combos(12))for(let b=0;b<3;b++)for(const r of rect)for(const s of rect){
 const L=[L0,L1,L2],common=r.filter(x=>s.includes(x));if(common.length!==1)continue;const i=r.indexOf(common[0]),j=s.indexOf(common[0]),sgn=-([1,-1,-1,1][i]*[1,-1,-1,1][j]);let C=Array(27).fill(0),ls=[0,1,2].filter(x=>x!==b);
 for(let k=0;k<4;k++){const p=[1,-1,-1,1][k],u=r[k],v=s[k];C[9*ls[0]+u]+=p;C[9*ls[1]+v]+=p*sgn;C[9*b+u]-=p;C[9*b+v]-=p*sgn}
 if(!C[0])continue;if(C[0]<0)C=C.map(t=>-t);vv++;if(test14(N,L,C)){found=[L,C];break outer}
}
console.log(JSON.stringify({type:'all-three',vv,found}));
const patterns=[[0,0],[1,0],[-1,0],[0,1],[0,0],[0,-1],[0,-1],[-1,0],[1,1]];
for(const [u,v,w] of [[4,6,12],[4,12,6],[6,12,4]]){
 let count=0,feas=0,wit=null;
 for(const L of combos(u))for(const M of combos(v))for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=i+1;k<3;k++)for(let l=0;l<3;l++)if(l!==j){
 const rows=[i,k,3-i-k],cols=[j,l,3-j-l],p=patterns[3*rows.indexOf(0)+cols.indexOf(0)];if(!p[0]&&!p[1])continue;count++;
 // Normalize the coefficient at the identity to 1. Substitute u=U0+U1*t,v=V0+V1*t.
 const uv=p[0]?[p[0],-p[0]*p[1],0,1]:[0,1,p[1],0];
 let lower=null,upper=null,fail=false;
 for(let a=1;a<u&&!fail;a++)for(let b=1;b<v&&!fail;b++)for(let c=1;c<w;c++){
 let A=[0,0],B=[0,0];for(let z=0;z<9;z++){const [uu,vv]=patterns[z];if(!uu&&!vv)continue;const j=Math.floor(z/3),k=z%3, h=a*L[rows[j]]*(12/u)+b*M[cols[k]]*(12/v),d=R(h,h+c*12/w),m=uu*uv[0]+vv*uv[2],n=uu*uv[1]+vv*uv[3];A=plus(A,[m*d[0],m*d[1]]);B=plus(B,[n*d[0],n*d[1]])}
 const t=sg(B);if(!t){if(sg(A)<=0){fail=true;break}continue}
 const Q=[t===1?neg(A):A,t===1?B:neg(B)],gt=(x,y)=>sg(sub(mul2(x[0],y[1]),mul2(y[0],x[1])))>0;
 if(t===1){if(!lower||gt(Q,lower))lower=Q}else if(!upper||gt(upper,Q))upper=Q;
 if(lower&&upper&&!gt(upper,lower)){fail=true;break}
 }
 if(!fail){feas++;wit=[L,M,rows,cols,lower,upper]}
 }
 console.log(JSON.stringify({u,v,w,type:'two-by-seven',count,feas,wit}))
}

let c15=0,found15=null;
outer15:for(const L0 of combos(4))for(const L1 of combos(6))for(const L2 of combos(12))for(let b=0;b<3;b++)for(const r of rect)for(const s of rect){
 const L=[L0,L1,L2],common=r.filter(x=>s.includes(x));if(common.length!==1)continue;let P=Array(27).fill(0), Q=Array(27).fill(0),ls=[0,1,2].filter(x=>x!==b);
 for(let k=0;k<4;k++){const p=[1,-1,-1,1][k],u=r[k],v=s[k];P[9*ls[0]+u]=p;Q[9*ls[1]+v]=p;P[9*b+u]=-p;Q[9*b+v]=-p}
 const cp=P[0],cq=Q[0];if(!cp&&!cq)continue;
 const uv=cp?[cp,-cp*cq,0,1]:[0,1,cq,0];c15++;
 const ix=Array.from({length:27},(_,i)=>i).filter(i=>P[i]||Q[i]);
 const aco=ix.map(i=>P[i]*uv[0]+Q[i]*uv[2]),bco=ix.map(i=>P[i]*uv[1]+Q[i]*uv[3]);
 let lower=null,upper=null,fail=false;
 const gt=(x,y)=>sg(sub(mul2(x[0],y[1]),mul2(y[0],x[1])))>0;
 for(let a=1;a<4&&!fail;a++)for(let b=1;b<6&&!fail;b++)for(let c=1;c<12;c++){
 let A=[0,0],B=[0,0];for(let ii=0;ii<ix.length;ii++){let z=ix[ii],i=Math.floor(z/9),j=Math.floor(z/3)%3,k=z%3;
 const d=cos2[(a*L0[i]*3+b*L1[j]*2+c*L2[k])%12];A=plus(A,[aco[ii]*d[0],aco[ii]*d[1]]);B=plus(B,[bco[ii]*d[0],bco[ii]*d[1]])}
 const t=sg(B);if(!t){if(sg(A)<=0){fail=true;break}continue}
 const q=[t===1?neg(A):A,t===1?B:neg(B)];if(t===1){if(!lower||gt(q,lower))lower=q}else if(!upper||gt(upper,q))upper=q;
 if(lower&&upper&&!gt(upper,lower)){fail=true;break}
 }
 if(!fail){found15=[L,P,Q,lower,upper];break outer15}
}
console.log(JSON.stringify({type:'size-fifteen',c15,found15}));
