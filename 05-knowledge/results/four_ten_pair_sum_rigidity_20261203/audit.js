"use strict";

function choose(n,k){const out=[];function f(a,x){if(a.length===k){out.push(a);return;}for(let i=x;i<n;i++)f([...a,i],i+1);}f([],0);return out;}
function finite(q,m,sum){const good=[];for(let A of choose(q,m)){let D=new Set();for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)D.add(sum(A[i],A[j]));if(D.size===q-1&&!D.has(0))good.push(A);}return good;}
function hp(A){const n=A.length,F=Array.from({length:1<<n},()=>new Float64Array(n));for(let i=0;i<n;i++)F[1<<i][i]=1;
 for(let S=1;S<F.length;S++)for(let i=0;i<n;i++)if(F[S][i])for(let r=A[i]&~S;r;r&=r-1){const z=r&-r;F[S|z][31-Math.clz32(z)]+=F[S][i];}
 return F.at(-1).reduce((a,b)=>a+b,0);}
function pal(q,V){const Q=new Set(Array.from({length:q-1},(_,i)=>(i+1)**2%q));return V.map(a=>V.reduce((r,b,i)=>r|(Q.has((b-a+q)%q)?1<<i:0),0));}
function controls(){
 const F=[];
 for(const [q,m] of [[2,2],[4,3],[7,4],[11,5],[16,6]]){
  const S=q===7||q===11?(a,b)=>(a+b)%q:(a,b)=>a^b;
  const G=finite(q,m,S);
  F.push([q,m,G.length,G.slice(0,6)]);
 }
 const A7=Array.from({length:7},(_,i)=>i), A11=Array.from({length:11},(_,i)=>i);
 return {F,paths:[hp(pal(7,A7.slice(1))),hp(pal(7,A7)),hp(pal(11,A11.slice(1))),hp(pal(11,A11))]};
}

function completions(){
 const R=[1,3,4,5,9],v=choose(5,2),L=[0,...v.map(([i,j])=>(R[i]+R[j])%11)],A=pal(11,L),E=[];
 for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(v[i].every(k=>!v[j].includes(k)))E.push([i+1,j+1]);
 let reg=[],drt=[],evenSquares=0;
 const B=A.slice(),w=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
 const delRoot=B=>B.slice(1).map(x=>x>>1);
 for(let x=0;x<1<<15;x++){
  if(x){let [i,j]=E[31-Math.clz32(x&-x)];B[i]^=1<<j;B[j]^=1<<i;}
  if(!B.every(x=>w(x)===5))continue;
  let d=B.every((u,i)=>B.every((v,j)=>i===j||w(u&v)===2));
  reg.push({x:x^(x>>1),H:hp(delRoot(B)),full:hp(B),d});
  if(d)drt.push(x^(x>>1));
 }
 return {n:reg.length,reg,drt,E};
}
function more(){
 const R=[1,3,4,5,9],L=[0,...choose(5,2).map(([i,j])=>(R[i]+R[j])%11)],A=pal(11,L),C=completions(),ws=[0,10048,16437,26485];
 const w=x=>{let h=0;for(;x;x&=x-1)h++;return h;};
 const B=ws.map(x=>{let Q=A.slice();for(let k=0;k<15;k++)if(x>>k&1){let [i,j]=C.E[k];Q[i]^=1<<j;Q[j]^=1<<i;}return Q;});
 const h=(A,S)=>{const T=((1<<A.length)-1)^S;function rank(I,J){let basis=Array(A.length).fill(0),d=0;for(let i=0;i<A.length;i++)if(I>>i&1){
  let v=A[i]&J;while(v){const k=31-Math.clz32(v);if(!basis[k]){basis[k]=v;d++;break;}v^=basis[k];}
 }return d;}return rank(S,T)+rank(T,S);};
 const P=B.map(Q=>Q.slice(1).map(x=>x>>1));
 function cyc3(Q){return choose(Q.length,3).filter(([i,j,k])=>(Q[i]>>j&1)===(Q[j]>>k&1)&&(Q[i]>>k&1)!==(Q[i]>>j&1)).length;}
 function cyc4(Q){const T=Q.map((_,i)=>Q.reduce((m,x,j)=>m|(((x>>i)&1)<<j),0));let h=0;
 for(let a=0;a<Q.length;a++)for(let b=0;b<Q.length;b++)if(Q[a]>>b&1){let k=w(Q[b]&T[a]);h+=k*(k-1)/2;}return h;}
 const masks=Array.from({length:511},(_,i)=>i+1).sort((a,b)=>Math.min(w(a),10-w(a))-Math.min(w(b),10-w(b))||a-b);
 const patterns=masks.map(s=>[s,P.map(A=>h(A,s))]);
 const single=patterns.find(([s,t])=>new Set(t).size===4)||null;
 let pair=null;
 loop:for(let [s,u] of patterns)for(let [t,v] of patterns)if(s<t&&new Set(u.map((a,i)=>a+','+v[i])).size===4){pair=[s,t,u,v];break loop;}
 const pairOnly=patterns.filter(([s])=>w(s)===2);const simple=[];for(const [s,u] of pairOnly)for(const [t,v] of pairOnly)if(s<t&&new Set(u.map((a,i)=>a+','+v[i])).size===4)simple.push([s,t,u,v]);
 const low=patterns.filter(([s])=>Math.min(w(s),10-w(s))<=4);let lowPair=null;
 pick:for(const [s,u] of low)for(const [t,v] of low)if(s!==t&&new Set(u.map((a,i)=>a+','+v[i])).size===4){lowPair=[s,t,u,v];break pick;}
 const common=choose(11,2).map(([i,j])=>[L[i],L[j],B.map(Q=>w(Q[i]&Q[j]))]).filter(([a,b,V])=>V.join()==='2,2,1,1'||V.join()==='2,1,2,1').slice(0,20);
 return {cycles:P.map(Q=>[cyc3(Q),cyc4(Q)]), cyclesFull:B.map(Q=>[cyc3(Q),cyc4(Q)]),single,pair,common,simple:simple.slice(0,5),countSimple:simple.length,lowPair, pairTypes:[...new Set(pairOnly.map(x=>x[1].join(',')))],allPairs:pairOnly.map(x=>x[1]).reduce((a,t)=>a.map((x,i)=>x+t[i]),['','','','']).map(x=>x.slice(0,100)),jointSmall:[1,2,3,4,5].map(k=>new Set(ws.map((_,i)=>patterns.filter(([s])=>Math.min(w(s),10-w(s))<=k).map(([s,t])=>t[i]).join(','))).size),smallDist:[1,2,3,4,5].map(k=>[k,patterns.filter(([s])=>Math.min(w(s),10-w(s))<=k).reduce((a,[s,t])=>Math.max(a,new Set(t).size),0)])};
}

function nesting(q,B){const ans=[];for(const z of choose(B.length,3)){
 const X=z.map(j=>B[j]),P=[X[0]+X[1],X[0]+X[2],X[1]+X[2]].map(x=>x%q),A=pal(q,P);
 if(hp(A)===3){const U=pal(q,[0,...P]);ans.push([X,P,hp(U)]);}
 }return ans;}
const D=controls(),C=completions(),Q=more(),nest=[nesting(7,[0,1,2,4]),nesting(11,[1,3,4,5,9])];
if(D.F.map(x=>x[2]).join()!=='1,4,2,2,448'||C.reg.map(x=>x.H).join()!=='15745,15465,15565,15395'||C.drt.join()!=='0'||Q.jointSmall.join()!=='1,2,2,4,4'||Q.single[0]!==47||Q.lowPair.slice(0,2).join()!=='15,46'||nest[0].length!==1||nest[0][0][2]!==3||nest[1].length!==5||nest[1].some(x=>x[2]!==5))throw Error('audit');
console.log(JSON.stringify({fieldControls:D,regular:C,observables:Q,nesting:nest},null,2));
