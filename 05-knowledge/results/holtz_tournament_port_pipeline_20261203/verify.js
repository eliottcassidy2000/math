"use strict";

function mat(mask,diag=1){const N=4, X=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>Number(i===j&&diag)));let k=0;
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)X[i][j]=mask>>k++&1;return X}
function tile(mask){let R=[0,0,0,0,0], k=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(j===i+1||mask>>k++&1)R[i]|=1<<j;else R[j]|=1<<i;return R;}
function per(a){return a.length?a.flatMap((x,i)=>per(a.filter((_,j)=>i!==j)).map(y=>[x,...y])):[[]];}
const P=per([0,1,2,3,4]);
function can(r){return Math.min(...P.map(p=>{let z=0,k=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)z|=(r[p[i]]>>p[j]&1)<<k++;return z;}));}
function mul4(a,b){return a.map(row=>row.map((_,j)=>row.reduce((s,x,k)=>s+x*b[k][j],0)));}
function trace4(a){return a.reduce((s,row,i)=>s+row[i],0);}
function trp(a){return a.map((row,i)=>row.map((_,j)=>a[j][i]));}
function coloring(x){const y=mat(x,0);return can(tile(x));}

function calc(R){let n=R.length,N=1<<n,d=new Float64Array(N*n);
for(let i=0;i<n;i++) d[(1<<i)*n+i]=1;
for(let m=1;m<N-1;m++)for(let o=m;o;o&=o-1){const i=31-Math.clz32(o&-o),v=d[m*n+i];if(!v)continue;for(let b=R[i]&~m;b;b&=b-1){let z=b&-b;d[(m|z)*n+31-Math.clz32(z)]+=v;}}
return d.slice((N-1)*n).reduce((s,j)=>s+j,0);}
function rows(w){let n=(1+Math.sqrt(1+8*w.length))/2,R=Array(n).fill(0),k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(w[k++]==="1")R[i]|=1<<j;else R[j]|=1<<i;return R}
function flip(r,i,j){r[i]^=1<<j;r[j]^=1<<i;}
function c3(r){let b=0;for(let i=0;i<r.length;i++)for(let j=i+1;j<r.length;j++)for(let k=j+1;k<r.length;k++)if(!!(r[i]&1<<j)===!!(r[j]&1<<k)&&!!(r[j]&1<<k)===!!(r[k]&1<<i))b++;return b}
function one(r,h){let out=[];const c=c3(r);for(let i=0;i<r.length;i++)for(let j=i+1;j<r.length;j++){flip(r,i,j);let H=calc(r);if(H===h)out.push([i,j,c3(r)-c]);flip(r,i,j)}return out}

function host(r,t,U,core,extras){
 const n=r.length, R=r.map(BigInt), labels={};
 for(let i=1;i<=U;i++)if(i<=t||i>t+n){labels[i]=R.length;R.push(0n);}
 for(let i=1;i<=U;i++)if(labels[i]!==undefined){
   const v=labels[i];
   for(let j=1;j<i;j++)if(labels[j]!==undefined)R[v]|=1n<<BigInt(labels[j]);
   if(i>t+n)R[v]|=(1n<<BigInt(n))-1n;
   else for(let vj=0;vj<n;vj++)R[vj]|=1n<<BigInt(v);
 }
 return {R,E:core.concat(extras.map(([a,b])=>[labels[a],labels[b]])),labels};
}
const change=(R,i,j)=>{R[i]^=1n<<BigInt(j);R[j]^=1n<<BigInt(i)};
function scores(R,S){
 let Q=[],W=[];
 for(let i=0;i<R.length;i++)((S>>BigInt(i))&1n?Q:W).push(i);
 let V=((1n<<BigInt(R.length))-1n)^S;
 function rank(l,cut){
   let piv=new Map(),out=0;
   for(let i of l){let r=R[i]&cut;while(r){const b=r&-r;if(!piv.has(b)){piv.set(b,r);out++;break}r^=piv.get(b);}}
   return out;
 }
 return rank(Q,V)+rank(W,S)
}
function states(R,E){return Array.from({length:2**E.length},(_,s)=>{const T=R.slice();E.forEach(([i,j],k)=>{if(s&1<<k)change(T,i,j)});return T})}

const assert=require("node:assert/strict");
function partitions(n,k=1){if(!n)return [[]];const out=[];for(let j=k;j<=n;j++)for(let p of partitions(n-j,j))out.push([j,...p]);return out;}
const fa=n=>n?BigInt(n)*fa(n-1):1n;
function census(n){
 const f=fa(n);let U=0n,S=0n;
 for(const part of partitions(n)){
  let z=1n,v={},p=[],a=0;
  for(const j of part){z*=BigInt(j*(v[j]=(v[j]??0)+1));for(let k=0;k<j;k++)p.push(a+(k+1)%j);a+=j;}
  let free=0,plus=true,minus=true;const seen=new Set();
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
    if(seen.has(n*i+j))continue;
    let x=i,y=j,len=0;
    do{seen.add(Math.min(x,y)*n+Math.max(x,y));len++;[x,y]=[p[x],p[y]];}while(Math.min(x,y)!==i||Math.max(x,y)!==j);
    if(x!==i)plus=false;if((x!==i)!==Boolean(len&1))minus=false;free++;
  }
  const w=(f/z)*(1n<<BigInt(free));if(plus)U+=w;if(minus)S+=w;
 }
 assert.equal(U%f,0n);assert.equal(S%f,0n);return [U/f,S/f];
}
const tally=[];
for(let n=3;n<=11;n++){const [u,s]=census(n);tally.push([String(u),String(s),String((u-s)/2n)]);if(n>=4&&n!==5)assert.ok(3n*s<2n*u);}
assert.deepEqual(tally.slice(0,7),[["2","2","0"],["4","2","1"],["12","8","2"],["56","12","22"],["456","88","184"],["6880","176","3352"],["191536","2752","94392"]]);
assert.ok(3n*fa(12)<2n*(1n<<30n));
const U=mat(0,0),V=mat(3,0),W=trp(mat(1,0));assert.equal(can(tile(0)),can(tile(3)));
const Z=mul4(U,W);assert.ok(Z.every(r=>r.every(x=>x===0)));
const J=mul4(V,W);assert.equal(J[0][0],1);assert.equal(J.flat().reduce((a,b)=>a+b),1);
const isos=P.filter(p=>tile(0).every((row,i)=>tile(0).every((_,j)=>((row>>j)&1)===((tile(3)[p[i]]>>p[j])&1))));
for(const [i,o] of [
 [0,host([65284,48901,65304,65299,65411,65311,65343,65391,56832,63488,47616,57344,51200,37120,9218,16384].map((v,i)=>65535^v^(1<<i)),0,51,[[9,8]],[[21,22],[26,27],[32,33]])],
 [1,host([65282,65312,65283,65303,65319,65421,64831,65375,61440,28992,37632,9984,43008,50176,7168,18944],75,91,[[8,12]],[[53,54],[61,62],[73,74]])]
]){
 const list=states(o.R,o.E),b=(1n<<16n)-1n;const H=i===0?65537:458759, T=i===0?26:36;
 assert.equal(calc(list[0].slice(0,16).map(r=>Number(r&b))),H);
 assert.equal(calc(list[15].slice(0,16).map(r=>Number(r&b))),H+2);
 assert.equal(c3(list[0].slice(0,16).map(r=>Number(r&b))),T);
 assert.equal(c3(list[15].slice(0,16).map(r=>Number(r&b))),T);
 const ms=i===0?[8,21,26,31,50]:[60,69,76,88,8];
 const cuts=i===0?[[2,3,7,8,13,19,20,23,26,27,30,32],[8,14,15,21,22,25,27,31]]:[[6,7,10,11,12,15,67,68,77,78,88,90],[14,69,77,78,87,88]];
 const forms=i===0?[(a,b,c,d)=>19+a+2*b+2*c-2*d,(a,b,c,d)=>14+2*b-2*c]:[(a,b,c,d)=>18+a+2*b+2*c-2*d,(a,b,c,d)=>8+2*c+2*d];
 const dc=r=>r.toString(2).replaceAll("0","").length;
 const theta=x=>x*(x*x-1)/6;
 let keys=new Set(),dg;
 for(const [m,r] of list.entries()){
  const vals=cuts.map(v=>scores(r,v.reduce((a,j)=>a|(1n<<BigInt(j)),0n)));
  assert.deepEqual(vals,forms.map(f=>f(m&1,m>>1&1,m>>2&1,m>>3&1)));
  keys.add(vals.join());
  const d=r.map(dc).sort((a,b)=>a-b).join();if(m===0)dg=d;else assert.equal(d,dg);
  const s=ms.reduce((s,v)=>s+theta(1+dc(r[v])),0);
  const gains=i===0?[55,-231,-351,528]:[-3160,-1431,1891,2701];
  assert.equal(s,(H-1)/2+gains.reduce((v,g,j)=>v+(m>>j&1)*g,0));
 }
 assert.equal(keys.size,16);
}
console.log({tally,isos,verified:"both Fermat cores, all sixteen degree and entropy corners"});
