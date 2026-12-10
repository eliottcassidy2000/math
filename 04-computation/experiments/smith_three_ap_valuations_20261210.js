// Verify the full arithmetic-progression three-target Smith law.
'use strict';
function smith(A){
 let n=A.length,k=0,out=[];
 A=A.map(r=>r.map(BigInt));
 const sr=(i,j)=>[A[i],A[j]]=[A[j],A[i]];
 const sc=(i,j)=>{for(let r=0;r<n;r++)[A[r][i],A[r][j]]=[A[r][j],A[r][i]];};
 const ra=(i,j,q)=>{for(let c=0;c<n;c++)A[i][c]+=q*A[j][c];};
 const ca=(i,j,q)=>{for(let r=0;r<n;r++)A[r][i]+=q*A[r][j];};
 for(;k<n;k++){
  let found=false;
  for(let i=k;i<n&&!found;i++)for(let j=k;j<n;j++)if(A[i][j]){sr(i,k);sc(j,k);found=true;break;}
  if(!found)break;
  reduce:while(true){
   for(let i=k+1;i<n;i++)if(A[i][k]){
    ra(i,k,-(A[i][k]/A[k][k]));if(A[i][k])sr(i,k);continue reduce;
   }
   for(let j=k+1;j<n;j++)if(A[k][j]){
    ca(j,k,-(A[k][j]/A[k][k]));if(A[k][j])sc(j,k);continue reduce;
   }
   for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)if(A[i][j]%A[k][k]){ra(k,i,1n);continue reduce;}
   break;
  }
  out.push(A[k][k]<0n?-A[k][k]:A[k][k]);
 }
 return out;
}

const modulo=(x,p)=>(x%p+p)%p;
function degGcd(a,b,p){
 const tr=x=>{while(x.length&&x.at(-1)===0)x.pop();return x};
 a=tr(a.slice());b=tr(b.slice());
 while(b.length){let u=1;while(u*b.at(-1)%p!==1)u++;
   while(a.length>=b.length){const v=modulo(u*a.at(-1),p),j=a.length-b.length;
      for(let i=0;i<b.length;i++)a[j+i]=modulo(a[j+i]-v*b[i],p);tr(a)}
   [a,b]=[b,a];
 }
 return a.length-1;
}
function phasePoly(s){
 if(s===0)return [0,1];
 const u=[[1]];
 for(let i=1;i<=s;i++){
    const a=u[i-1],b=u[i-2]||[],c=Array(Math.max(a.length,b.length+1)).fill(0);
    a.forEach((v,j)=>c[j]-=v);b.forEach((v,j)=>c[j+1]-=v);u.push(c)
 }
 const a=u[s].slice();
 for(let e=1;e<=2;e++)(u[s-e]||[]).forEach((v,j)=>a[j+e]=(a[j+e]||0)+(e===1?2:1)*v);
 a[0]=0;return a;
}
const units=(q,p)=>Array.from({length:q-1},(_,i)=>i+1).filter(i=>i%p);
function test(p,s,g,h,phase,weight=1){
 const q=p**g,Hmod=p**h,Gmod=Hmod*q,Fmod=Gmod*q;
 const F=units(Fmod,p),G=units(Gmod,p),H=units(Hmod,p);
 let d=1,z=phase%Hmod;while(z!==1){z=z*phase%Hmod;d++}
 const cyc=Array(d+1).fill(0);cyc[0]=p-1;cyc[d]=1;
 const r=[],c=[],out=[];
 let piv=0;
 for(let i=0;i<=s+2*g;i++){
     const residue=i%g,chain=Math.floor((s-residue)/g),inChain=Math.floor(i/g);
     if(inChain>chain+2)throw Error('chain end');
     if(inChain<=chain){
         for(let x of F){r.push([i,x]);c.push([s-i,x]);piv++}
     }
 }
 for(let i=s+1;i<=s+2*g;i++){
    const U=i<=s+g?G:H;
    for(let x of U){r.push([i,x]);c.push([i,x])}
 }
 const mat=r.map(([i,x])=>c.map(([j,y])=>+((i+j===s&&(x-y)%Fmod===0)||
   (i+j===s+g&&(x-y)%Gmod===0))+weight*(i+j===s+2*g&&(x-phase*y)%Hmod===0)));
 for(let k=0;k<piv;k++){
    if(mat[k][k]!==1)throw Error('pivot');
    for(let l=k+1;l<mat.length;l++)if(mat[l][k]){
        const v=mat[l][k];
        for(let j=k;j<mat.length;j++)mat[l][j]-=v*mat[k][j];
    }
 }
 const got=smith(mat.slice(piv).map(a=>a.slice(piv))).map(v=>{let k=1;while(v%BigInt(p)===0n){v/=BigInt(p);k*=p}if(weight===1&&v!==1n)throw Error('foreign torsion');return k});
 for(let i=0;i<g;i++){
    const t=Math.floor((s-i)/g);
    if(t===-1){out.push(...Array(G.length).fill(1),...Array(H.length).fill(q));continue}
    const poly=phasePoly(t),row=Array(d).fill(0);
    poly.forEach((v,j)=>row[j%d]+=v*weight**j);
    const local=smith(Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>row[(i-j+d)%d])));
    out.push(...Array((q-2)*H.length).fill(q**(t+1)),...Array(H.length).fill(q**(t+2)));
    for(let u=0;u<d;u++){
       let a=local[u]??0n,ex=0;
       if(a===0n)ex=g;
       else while(ex<g&&a%BigInt(p)===0n){ex++;a/=BigInt(p)}
       out.push(...Array(H.length/d).fill(p**(g*t+ex)),...Array(H.length/d).fill(p**(g*(t+2)-ex)));
    }
 }
 out.sort((a,b)=>a-b);
 if(got.join()!==out.join())throw Error(JSON.stringify({p,s,g,h,phase,got,out}));
 return got;
}
let cnt=0;
for(const [p,g,h,maxS] of [[2,1,2,12],[2,1,3,9],[2,2,2,5],[2,3,1,4],[3,1,1,7],[3,1,2,3],[3,2,1,2],[5,1,1,3],[7,1,1,1]]){
 for(let s=0;s<=maxS;s++)for(let z of units(p**h,p)){
   test(p,s,g,h,z);cnt++;
 }
}
for(let z of [1,5]){const a=test(2,4,1,4,z);cnt++;console.log(z+': '+JSON.stringify(a.reduce((f,v)=>(f[v]=(f[v]||0)+1,f),{})))}
for(const [p,g,h,w] of [[2,2,2,3],[3,1,1,2],[5,1,1,3]])for(let s=0;s<=4;s++)for(let z of units(p**h,p)){test(p,s,g,h,z,w);cnt++}
console.log(cnt+' exact compressed integer Smith checks, including coarse weights');
