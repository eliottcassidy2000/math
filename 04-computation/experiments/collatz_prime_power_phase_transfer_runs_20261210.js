// Exact controls for prime-power unit-direction Collatz run minima.
"use strict";
const need=(v,msg)=>{if(!v)throw Error(msg);};
const mod=(a,p)=>(a%p+p)%p;
function parts(n){
 if(!n)return [[]];
 return Array.from({length:n},(_,i)=>i+1).flatMap(k=>parts(n-k).map(t=>[k,...t]));
}
function orders(parts){
 const out=[], rem=parts.slice(),cur=[];
 function get(){
  if(rem.every(x=>!x)){out.push(cur.slice());return;}
  for(let i=0;i<rem.length;i++)if(rem[i]){rem[i]--;cur.push(i);get();cur.pop();rem[i]++;}
 }
 get();return out;
}
function test(H,p,h){
 const m=p*h;
 for(let k=0;k<m;k++)if(H[(k+1)%m]<H[k]-1)return null;
 if(H.every(x=>x===H[0]))return null;
 const starts=[];
 for(let k=0;k<m;k++)if(H[k]!==H[(k+m-1)%m]-1)starts.push(k);
 const r=starts.length;
 for(let j=0;j<h;j++){
  const a=Array(p).fill(0),b=Array(p).fill(0);
  for(let i=0;i<p;i++){a[H[j+i*h]]++;b[H[i*h]]++;}
  need(a.join()===b.join(),"packet not balanced");
 }
 if(r<2*h){
  need(new Set(H).size===p,"few runs without full level set");
  const as=Array.from({length:p},()=>Array(p).fill(0)),bs=Array.from({length:p},()=>Array(p).fill(0));
  const reach=Array.from({length:p},(_,i)=>new Set([i]));
  for(let i=0;i<r;i++){
   const k=starts[i],v=starts[(i+1)%r]+(i+1===r?m:0),z=mod(k+H[k],p);
   const a=p-1-H[k],b=H[(v-1)%m];need(v-k===p-a-b,"run interval");
   as[z][a]++;bs[z][b]++;
  }
  let d=0;
  for(let z=0;z<p;z++)for(let a=1;a<p;a++){
   need(as[z][a]===bs[z][p-a],"phase tails differ");
   if(as[z][a]){d+=as[z][a];reach[z].add(mod(z+a,p));reach[mod(z+a,p)].add(z);}
  }
  for(let z=0;z<p;z++)for(let i=0;i<p;i++)if(reach[i].has(z))for(const j of reach[z])reach[i].add(j);
  need(reach[0].size===p&&d===r-h,"transfer graph");
 }
 return r;
}
let boards=0, valid=0, checks=0;
const exact={};
for(const [p,h] of [[2,2],[2,4],[2,8],[2,16],[3,3]]){
 let best=Infinity;const H=Array(p*h);
 for(const ms of parts(p)){
  const P=orders(ms);
  function fill(j){
   if(j===h){boards++;const r=test(H,p,h);if(r!==null){valid++;best=Math.min(best,r);};return;}
   for(const q of P){for(let i=0;i<p;i++)H[i*h+j]=q[i];fill(j+1);}
  }
  fill(0);
 }
 need(best===h+p-1,"wrong exhaust minimum");
 exact[p*h]=best;
}
for(const p of [2,3,5,7,11,13,17,19])for(let h=p;h*p<100000;h*=p){
 const H=Array.from({length:p*h},(_,k)=>mod(Math.floor(k/h)-k%h,p));
 need(test(H,p,h)===h+p-1,"construction count");checks++;
}
function compositions(n,r){
 if(r===1)return [[n]];
 const o=[];for(let j=1;j<=n-r+1;j++)for(const a of compositions(n-j,r-1))o.push([j,...a]);return o;
}
let arbitraryDirections=0,optimalDirections=0;
for(const [A,B,p,h] of [[1,2,2,2],[2,1,2,2],[2,3,2,2],[3,4,2,2],[1,2,2,4],[2,1,2,4]]){
 const q=p*h;
 for(let r=1;r<Math.min(2*h,5);r++){
  for(const aa of compositions(A*q,r))for(const bb of compositions(B*q,r)){
   let x=0,y=0;const packets=new Map();arbitraryDirections++;
   for(let j=0;j<r;j++){
    for(let i=0;i<aa[j];i++,x++){
     const t=B*x-A*y,k=Math.floor(x/A)%q;
     if(!packets.has(t))packets.set(t,Array(q).fill(0));
     packets.get(t)[k]++;
    }
    y+=bb[j];
   }
   let good=true,primitive=false;
   for(const f of packets.values()){
    const c=Array(h).fill(0);for(let k=0;k<q;k++)c[k%h]+=f[k];
    if(c.some(v=>v!==c[0])){good=false;break;}
    if(f.some(v=>v!==f[0]))primitive=true;
   }
   if(good&&primitive){
    optimalDirections++;
    need(aa.every(v=>v%A===0)&&bb.every(v=>v%B===0),"non-aligned optimal direction");
    need(r>=h+p-1,"too few runs in arbitrary direction");
   }
  }
 }
}

// The m=6 pure spectrum: four runs force exactly two residues on both axes.
let pureSixBoards=0,pureSixHits=0;
for(const aa of compositions(12,4))for(const bb of compositions(12,4)){
 pureSixBoards++;let x=0,y=0,mask=0,good=true;const S=new Map();
 function pt(s){
  const kx=Math.floor(x/2),ky=Math.floor(y/2),z=[x%2,y%2,kx-ky].join(",");
  if(!S.has(z))S.set(z,new Int8Array(6));S.get(z)[kx%6]+=s;
 }
 for(let i=0;i<4;i++){pt(1);x+=aa[i];pt(-1);y+=bb[i];}
 for(const v of S.values()){
  const u=v[0]-v[3],w=v[1]-v[4],t=v[2]-v[5];
  if(u!==t||w!==-t){good=false;break;} // T^2-T+1
  if(u-w+t!==0)mask|=1; // T+1
  const j0=v[0]+v[3],j1=v[1]+v[4],j2=v[2]+v[5];
  if(j0!==j1||j0!==j2)mask|=2; // T^2+T+1
 }
 if(good&&mask===3)pureSixHits++;
}
need(pureSixHits===0,"a four-run pure m=6 word");
console.log(JSON.stringify({boards,valid,largeConstructions:checks,exact,arbitraryDirections,optimalDirections,pureSixBoards,pureSixHits}));
