#!/usr/bin/env node
"use strict";
const fs=require("node:fs"),path=require("node:path");
function refine(H,extra){
const primes=[3,5,7,11,13,17], W=primes.reduce((z,p)=>z*p,1), K=H+1, S=3*K*K, Hmask=(1<<H)-1;
const ok=Uint8Array.from({length:W},(_,i)=>+primes.every(p=>i%p)), doub=new Uint8Array(2*W+1);doub.set(ok);doub.set(ok,W);doub[2*W]=ok[0];
const D=new Uint8Array(K**3);for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++)D[(a*K+b)*K+c]=Math.abs(Math.abs(a-b)-Math.abs(b-c));
const rowsA=Array.from({length:K},()=>new Uint16Array(S)),rowsB=Array.from({length:K},()=>new Uint16Array(S)),rowsY=Array.from({length:K},()=>new Uint8Array(S));
const best=[136,23,13],where=[],calls=Array(extra.length+1).fill(0),chosen=Array(extra.length+1).fill(0);
function cuts(g,l,r){let first=-1,last=-1,out=[],cnt=0;for(let i=l;i<=r;i++)if(g[i]){
 if(last>=0&&i-last>H){out.push([first,last,cnt]);first=i;cnt=0;}if(first<0)first=i;last=i;cnt++;
}if(first>=0)out.push([first,last,cnt]);return out;}
function dp(g,l,r){
for(let i=0;i<K;i++){rowsA[i].fill(0);rowsB[i].fill(0);rowsY[i].fill(255);}
let b=[0,0,0],mask=0,L=new Uint16Array(r-l+1);
for(let i=l;i<=r;i++){L[i-l]=g[i]?mask:0;mask=((mask<<1)|g[i])&Hmask;}
for(let i=l;i<=r;i++){
 const k=i%K,a0=rowsA[k],b0=rowsB[k],y0=rowsY[k];a0.fill(0);b0.fill(0);y0.fill(255);
 for(let C=L[i-l];C;C&=C-1){let c=32-Math.clz32(C&-C),j=i-c,kj=j%K,A1=rowsA[kj],B1=rowsB[kj],Y1=rowsY[kj];
  for(let B=L[j-l];B;B&=B-1){let b1=32-Math.clz32(B&-B),k=j-b1,q0=3*(b1*K+c);
   for(let X=L[k-l];X;X&=X-1){let a=32-Math.clz32(X&-X),ab=a*K+b1,y=D[ab*K+c],m=y%3,key=3*ab+m,z=1+(Y1[key]===y?B1[key]:A1[key]),q=q0+m;
    if(z-1>b[m])b[m]=z-1;
    if(y0[q]===y){if(z>a0[q])a0[q]=z;}
    else if(z>a0[q]){b0[q]=a0[q];a0[q]=z;y0[q]=y;}
    else if(z>b0[q])b0[q]=z;
   }
  }
 }
}
return [b[0],23,13];
}
function dominated(b){return b.every((x,i)=>x<=best[i]);}
function search(g,l,r,off,b,phase){
 const depth=phase.length;if(dominated(b))return;chosen[depth]++;
 if(depth===extra.length){where.push([off+l,off+r,phase,b[0]]);return;}
 const p=extra[depth],children=[];
 for(let a=0;a<p;a++){
  if(depth===0&&(l+r)%W===0&&a>(l+r-a+p)%p)continue;
  if(dominated(b))break;
  let x=g.slice(l,r+1),o=off+l,first=(a-o%p+p)%p;for(let i=first;i<x.length;i+=p)x[i]=0;
  for(let [L,R,N] of cuts(x,0,x.length-1)){
   if(N-4<=best[0])continue;
   const q=dp(x,L,R).map((v,i)=>Math.min(v,b[i]));calls[depth+1]++;
   if(!dominated(q))children.push([x,L,R,o,q,[...phase,a]]);
  }
 }
 children.sort((u,v)=>v[4][0]-u[4][0]);for(let C of children)search(...C);
}
const seg=cuts(doub,0,2*W).slice(1,-1).filter(([l,r])=>l<W&&l<=(W-r%W)%W).map(([l,r])=>{calls[0]++;return[doub,l,r,0,dp(doub,l,r),[]];}).sort((a,b)=>b[4][0]-a[4][0]);
for(const q of seg)search(...q);
return {H,extra,best,calls,chosen,where};
}
function extract(seg){
const [l,r,rr1,L]=seg,H=11,K=H+1,K3=K**3,ps=[3,5,7,11,13,17,19,23,29,31,37,41,43],rr=[0,0,0,0,0,0,...rr1];
const good=i=>i>=l&&i<=r&&ps.every((p,j)=>i%p!==rr[j]),D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c)),T=new Uint16Array((r-l+1)*K3),f=(i,a,b,c)=>((i-l)*K+a)*K*K+b*K+c;
let E=[],best=0;
for(let i=l;i<=r;i++)if(good(i))for(let c=1;c<=H;c++)if(good(i-c))for(let b=1;b<=H;b++)if(good(i-c-b))for(let a=1;a<=H;a++)if(good(i-c-b-a)&&D(a,b,c)%3===0){let y=D(a,b,c),z=1;for(let d=1;d<=H;d++)if(good(i-c-b-a-d)&&D(d,a,b)%3===0&&D(d,a,b)!==y)z=Math.max(z,1+T[f(i-c,d,a,b)]);T[f(i,a,b,c)]=z;if(z>best){best=z;E=[]}if(z===best)E.push([i,a,b,c]);}
if(best!==L+1)throw Error([seg,best]);
let Q=Array.from({length:best+4},(_,i)=>i).filter(p=>p>43&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d));let words=[];
function back(i,a,b,c,w){let z=T[f(i,a,b,c)],y=D(a,b,c);if(z===1){let t=i-a-b-c,S=[t,t+a,t+a+b,i];for(let j=w.length-1;j>=0;j--)S.push(S.at(-1)+w[j]);let bad=Q.filter(p=>new Set(S.map(x=>x%p)).size===p);words.push({start:t,span:2*(S.at(-1)-t),word:[a,b,c,...w.slice().reverse()],bad});return;}
for(let d=1;d<=H;d++)if(good(i-c-b-a-d)&&D(d,a,b)%3===0&&D(d,a,b)!==y&&T[f(i-c,d,a,b)]===z-1){w.push(c);back(i-c,d,a,b,w);w.pop();}}
for(const row of E)back(...row,[]);return words;
}
const R=refine(11,[19,23,29,31,37,41,43]);
const words=R.where.map(extract), pass=words.flat().filter(y=>!y.bad.length);
const record=fs.readFileSync(path.join(__dirname,"gilbreath-cap-eleven-exact-all-prime-137-word.txt"),"utf8").trim();
if(R.where.length!==2||pass.length!==1||pass[0].word.join()!==record)throw Error("frontier");
console.log(JSON.stringify({R,rows:words.map(W=>({count:W.length,hist:W.reduce((d,{bad})=>(d[bad.join()]=(d[bad.join()]??0)+1,d),{})})),pass},null,2));
