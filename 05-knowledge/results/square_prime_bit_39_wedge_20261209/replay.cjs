"use strict";
const eq=(a,b,m)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(m+": "+JSON.stringify([a,b]));};
const R=n=>Array.from({length:n},(_,i)=>i);
function perms(a){return a.length?a.flatMap((x,j)=>perms(a.filter((_,i)=>i!==j)).map(p=>[x,...p])):[[]];}
const ps=perms(R(5)), p6=perms(R(6));
const free=[[0,2],[0,3],[0,4],[1,3],[1,4],[2,4]], all=R(5).flatMap(i=>R(5).slice(i+1).map(j=>[i,j]));
const key=(i,j)=>5*i+j, id=Object.fromEntries(free.map(([i,j],k)=>[key(i,j),k]));
const cls=R(64).map(z=>{
 function win(i,j){return i<j?(j===i+1?1:1-((z>>id[key(i,j)])&1)):1-win(j,i);}
 let k=1023;
 for(const p of ps){let b=0;all.forEach(([i,j],t)=>{b|=win(p[i],p[j])<<t;});k=Math.min(k,b,b^1023);}
 return k;
});
const loads=R(64).map(z=>[[0,5],[1,4],[2,3]].map(([i,j])=>((z>>i)&1)+((z>>j)&1)).join(""));
const J=R(64).map(z=>loads[z]+":"+cls[z]);
const line=R(64).map(z=>[cls[z],cls[z^63]].sort((a,b)=>a-b).join(":"));
eq([new Set(cls).size,new Set(J).size,new Set(line).size],[10,39,20],"inherited interfaces");
const fold=x=>Math.min(x,7-x);
const q=R(64).map(x=>4*fold(x>>3)+fold(x&7)), w=q.map(x=>4*Math.min(x>>2,x&3)+Math.max(x>>2,x&3));
const allKeys=[J,cls,line].map(z=>{const t=[...new Set(z)];return z.map(k=>t.indexOf(k));});
let best=Array(4).fill(null), stats=Array.from({length:4},()=>new Map());
function feed(placement,mask,shadows){
 const [s,t,u,v]=shadows, sets=[new Set(),new Set(),new Set(),new Set()];
 for(let i=0;i<64;i++){
  sets[0].add(s[i]*16+w[t[i]^mask]); sets[1].add(u[i]*16+w[t[i]^mask]);
  sets[2].add(v[i]*16+w[t[i]^mask]); sets[3].add(s[i]*16+q[t[i]^mask]);
 }
 for(let j=0;j<4;j++){
  let n=sets[j].size;
  stats[j].set(n,(stats[j].get(n)||0)+1);
  if(!best[j]||n<best[j][0])best[j]=[n,placement,mask];
 }
}
for(const p of p6){
 const layout=R(64).map(m=>p.reduce((s,x,j)=>s+(((m>>x)&1)<<j),0));
 for(let t=0;t<64;t++)feed(p,t,[allKeys[0],layout,allKeys[1],allKeys[2]]);
}
console.log(best,stats.map(t=>[...t].sort((a,b)=>a[0]-b[0])));
console.log("blind complement loops",R(32).filter(i=>cls[i]===cls[i^63]).map(i=>[i,i^63,cls[i]]));
function cells(p,t,coarse){
 const out={};
 for(let m=0;m<64;m++){
  let layout=p.reduce((s,x,j)=>s+(((m>>x)&1)<<j),0)^t;
  let j=coarse[layout];(out[j]??=[]).push(m);
 }
 return Object.values(out);
}
for(let j=0;j<4;j++){
 const [n,p,t]=best[j]; const key=[J,cls,line,J][j],cs=cells(p,t,j===3?q:w);
 console.log(j,cs.map(v=>new Set(v.map(x=>key[x])).size).sort((a,b)=>a-b));
}

eq(best.map(x=>x[0]),[52,40,26,64],"sharp signed layout minima");
eq(R(32).filter(i=>cls[i]===cls[i^63]),[6,14,20,28],"the four merged-node blind lines");
function width(m,K=4n,shrink=true){
 let n=BigInt(m), k=BigInt(n.toString(2).length-1), b=1n<<k, W=1n;
 const num=shrink?k*b+n-b:1n, den=shrink?b:1n;
 while(W*num<=K*n*n*n*den)W*=4n;
 return W;
}
for(let m=32;m<=1024;m++){
 for(const W of [width(m),width(m,1n<<20n,false)])if(W<4n)throw Error("width");
 eq(String(width(4*m,1n<<20n,false)),String(64n*width(m,1n<<20n,false)),"exact full width scaling");
 const a=width(m),b=width(m+1);
 if(b!==a&&b!==4n*a)throw Error("width skips a radix-four chart");
 const q=m*m, p=Math.floor(Math.sqrt(2*q));
 if(!(p*p<=2*q && 2*q<(p+1)**2 && 2*q-p*p<3*m))throw Error("square midpoint");
}
function mod(a,m){return (a%m+m)%m;}
for(const W of [16,64,256]){
 for(let t=0;t<W;t++)for(let s=0;s<W;s++){
   const sp=mod(s+W/2,W), tp=mod(t+W/2,W);
   eq([mod(s+t,W),mod(s-t,W)],[mod(sp+tp,W),mod(sp-tp,W)],"doubled count shadows");
   if((s<W/2)===(sp<W/2))throw Error("missing top bit");
 }
 for(let old=-9;old<=9;old++)for(let r=0;r<W/2;r++)for(let delta=-W/8+1;delta<W/8;delta++){
  const D=old*W+r+delta, res=mod(D,4*W);
  if(res>=2*W)continue;
  const n=(D-res)/(4*W);
  if(![-2,-1,0].includes(4*n-old))throw Error("seam ranges");
  if(old===0?n!==0:Math.abs(n)>=Math.abs(old))throw Error("sheet contraction");
 }
}
console.log("PASS: 39/20/wedge minima, both exact square moduli, and shadow/sheet guards.");
