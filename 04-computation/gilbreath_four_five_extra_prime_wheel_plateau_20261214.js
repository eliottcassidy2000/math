"use strict";
const P=[3,5,7,11,13,17,19,23],M=P.reduce((a,b)=>a*b,1),B=new Uint8Array(Math.ceil(M/8));for(const p of P)for(let x=0;x<M;x+=p)B[x>>>3]|=1<<(x&7);
const Q=[29,31,37,41,43,47,53,59],far=[101,103,107,109,113];
const K=9,L=new Uint16Array(K),C=new Uint32Array(K),W=Array.from({length:K},()=>new Map()),near=Array.from({length:K},()=>new Map()),r=new Int32Array(16),first=[];let idx=0;
function add(v,wrap){
 const c=idx&15;r[c]=v;for(let j=1;j<9&&j<=idx;j++){
  if(wrap>0&&j<wrap)continue;
  const x=r[(idx-j)&15],t=v-x;
  if(t>=L[j]){
   if(t>L[j]){L[j]=t;C[j]=0;W[j].clear();}
   C[j]++;let key=0;for(let i=idx-j+1;i<=idx;i++)key=key*32+r[i&15]-r[(i-1)&15];let d=W[j].get(key);if(d)d[0]++;else W[j].set(key,[1,x]);
  }
  if(j>=5&&r[(idx-1)&15]-r[(idx-j+1)&15]>=29){
   let key=0;for(let i=idx-j+1;i<=idx;i++)key=key*32+r[i&15]-r[(i-1)&15];const d=near[j].get(key);if(d)d[0]++;else near[j].set(key,[1,x]);
  }
 }idx++;
}
for(let v=0;v<M;v++)if(!(B[v>>>3]>>(v&7)&1)){if(first.length<8)first.push(v);add(v,0);}
first.forEach((v,j)=>add(v+M,j+1));
if(String(L)!=="0,20,23,29,33,36,39,45,47"||String(C)!=="0,12,2,1,4,2,6,4,4")throw Error("base maxima");
function dec(x,j){const a=[];while(j--){a.unshift(x%32);x=Math.floor(x/32);}return a;}
function sum(w){const a=[0];for(let g of w)a.push(a.at(-1)+g);return a;}
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function gain(I,end=null){
 let G=[];for(const p of Q){let s=[];I.forEach((x,i)=>{if(end===null||x%p&&x%p!==end%p)s[x%p]=(s[x%p]??0)|(1<<i);});let a=s.filter(x=>x&(x-1));if(a.length)G.push(a);}
 let best=0;function f(j,m,c){if(j===G.length){best=Math.max(best,pop(m)-c);return;}for(let s of [0,...G[j]])f(j+1,m|s,c+(s!==0));}f(0,0,0);return best;
}
function intern(j,k){let S=new Set();for(let w of near[j].keys()){const a=dec(w,j).slice(1,-1),s=sum(a);if(s.length-gain(s)<=k)S.add(a.join(","));}return S;}
if(intern(8,4).size)throw Error("four-prime length");
function join(S,k){const D={};for(let x of S){let a=x.split(",").map(Number);(D[a.slice(0,-1).join(",")]??=[]).push(a.at(-1));}
 let Y=new Set(),pairs=0;for(let x of S){let a=x.split(",").map(Number);for(let b of D[a.slice(1).join(",")]??[]){const t=[...a,b],s=sum(t);pairs++;if(s.length-gain(s)<=k)Y.add(t.join(","));}}return [pairs,Y];}
const S=intern(8,5),[n,H]=join(S,5);if(S.size!==108||n!==15||String([...H])!=="3,1,14,1,14,1,3"||join(H,5)[1].size)throw Error("five-prime length");
const rare=[...near[7]].filter(([k])=>dec(k,7).join(",")===[...H][0]);
if(rare.length!==1||rare[0][1][0]!==1||rare[0][1][1]!==55773199)throw Error("rare placement");
const rareWord=[2,3,1,14,1,14,1,3,2],rareStart=55773197;
const check=Array.from({length:42},(_,i)=>i).filter(i=>P.every(p=>(i+rareStart)%p));
if(String(check)!==String(sum(rareWord))||!P.some(p=>(rareStart+1)%p===0)||!P.some(p=>(rareStart+40)%p===0))throw Error("rare exterior");
function count(a,qs){const I=a.slice(1,-1),end=a.at(-1);let n=0n;for(let i=0;i<(1<<I.length);i++){let x=[0,end],r=0;for(let j=0;j<I.length;j++)if(i>>j&1){x.push(I[j]);r++;}let p=1n;for(let q of qs)p*=BigInt(q-new Set(x.map(x=>x%q)).size);n+=(r%2?-p:p);}return n;}
for(let k of [4,5]){const bank=[];
 for(let j=k+1;j<=(k===4?7:9);j++){
  const A=j===9?[[rareWord,[1,rareStart]]]:[...new Map([...(j===k+1?W[j]:[]),...near[j]])].map(([h,v])=>[dec(h,j),v]);
  for(const [w,[f,x]] of A){const a=sum(w),u=a.at(-1),I=a.slice(1,-1);if(u>=L[k+1]&&I.length-gain(I,u)<=k)bank.push({a,u,f,x});}
 }
 bank.sort((x,y)=>y.u-x.u);
 if(bank.length!==(k===4?3:67)||bank[0].u!==(k===4?37:45))throw Error("bank size");
 for(let m=0;m<32;m++){
  const p=Q.slice(0,5).filter((_,i)=>m>>i&1);if(p.length>k)continue;
  const qs=p.concat(far.slice(0,k-p.length));let h=0,n=0n;
  for(const x of bank){if(h&&x.u<h)break;const f=count(x.a,qs);if(f){h=x.u;n+=BigInt(x.f)*f;}}
  const H=k===4?(p.includes(29)&&p.includes(31)?37:36):p.includes(31)?45:39;
  const N=k===4?(H===37?2n:48n):H===45?48n:p.includes(29)?1200n:720n;
  if(h!==H||n!==N)throw Error(JSON.stringify({p,k,h,n:n.toString()}));
 }
}
console.log("4/5 far-prime split and multiplicities verified");
