"use strict";
"use strict";
const primes=[3,5,7,11,13,17],P=255255,inc=[0,1,2,3,4,5,6,7,7,6,5,4,3,2,1,0];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const shapes=[];
let lower=Infinity;
for(let w=0;w<16384;w++){
 let z=[0],k=0;for(const a of inc)z.push(z.at(-1)+(a?((w>>k++&1)?a:-a):0));
 let lo=Math.min(...z);z=z.map(x=>x-lo);
 let T=z.reduce((a,b)=>a+b,0);lower=Math.min(lower,T);
 const masks=primes.map(p=>{
   let M=0;for(let u=0;u<p;u++){let t=0,bits=1;for(const a of z){t=(t+2*(u+a))%p;bits|=1<<t;}
   if(bits!==(1<<p)-1)M|=1<<u;}return M;});
 shapes.push({w,z,T,masks});
}
const invMod=(a,n)=>{let t=1,u=0;while(n){let q=Math.floor(a/n);[a,n]=[n,a-q*n];[t,u]=[u,t-q*u];}return t;};
const correction=new Int32Array(P), slope=new Int16Array(P),wrong=[],ties=[],wset=new Set(), caps=[];let nStates=0,maxK=0,maxCut=0,tableBuild=0, nTable=0, winWords={};
for(let b=0;b<64;b++){
 const js=primes.map((p,j)=>[p,j]).filter(([p,j])=>b>>j&1), R=js.reduce((d,[p])=>d*p,1), D=P/R;
 const W=(b&1)?((b&2)?12700:1639):9558, star=shapes[W];
 const eligible=shapes.filter(a=>js.every(([p,j])=>a.masks[j]>0)).sort((a,c)=>a.T-c.T||a.w-c.w);
 if(eligible[0].w!==W||eligible[1].T===star.T)throw Error(JSON.stringify([b,eligible.slice(0,2)]));
 wset.add(W);
 const table=new Int32Array(R).fill(-2);
 function get(u){if(table[u]!==-2)return table[u];nTable++;
   for(let j=0;j<eligible.length;j++){const a=eligible[j];if(js.every(([p,j])=>a.masks[j]>>(u%p)&1))return table[u]=a.w;}
   return table[u]=-1;
 }
 for(let r=0;r<R;r++)if(gcd(r,R)===1){
   const vi=R>1?(invMod(r,R)+R)%R:0;if(R>1&&r*vi%R!==1)throw Error('inverse');
   let kstar=1;while(kstar<=R&&!js.every(([p,j])=>star.masks[j]>>((kstar*vi)%p)&1))kstar++;
   if(kstar>R)throw Error("no template");
   correction[D*r]=D*kstar;slope[D*r]=2*star.T;nStates++;maxK=Math.max(maxK,kstar);
   let J=0,neq=0,cuts=[];
   for(let k=1;k<kstar;k++){
     const w=get(k*vi%R);if(w===-1)continue;const T=shapes[w].T;if(T<=star.T)throw Error(JSON.stringify([D,R,r,k,T,star.T]));
     const c=17*(kstar-k),d=T-star.T,lim=Math.floor((c-1)/d);
     J=Math.max(J,lim);if(c%d===0&&c/d%R===r)neq=Math.max(neq,c/d);
     cuts.push([k,T,w]);
   }
   maxCut=Math.max(maxCut,J);
   for(let t=r||R;t<=Math.max(J,neq);t+=R){
     let score=t*star.T+17*kstar, v=[score,W,kstar,star.T], ways=0;
     for(const [k,T,w] of cuts){let x=t*T+17*k;if(x===score)ways++;if(x<v[0])v=[x,w,k,T];}
     if(v[0]<score){wrong.push([D*t,2*D*v[0],2*D*score,v[1],D*v[2],W,D*kstar,v[3],star.T,R,r]);winWords[v[1]]=(winWords[v[1]]??0)+1;}
     if(ways)ties.push([D*t,2*D*score,R,r,v[0]===score]);
   }
 }
}
wrong.sort((a,b)=>a[0]-b[0]);ties.sort((a,b)=>a[0]-b[0]);
let shifts=primes.map(p=>{const k=P/p;let r=0;while(r<P&&correction[r]===correction[(r+k)%P])r++;return [p,k,r,correction[r],correction[(r+k)%P]];});
const last=wrong.at(-1);
if(nStates!==255255||wrong.length!==336||ties.some(t=>t[4])||last[0]!==1045330||last[1]!==184391350||last[2]!==185144960||last[3]!==12700||shifts.some(x=>x[2]===P))throw Error('certificate');
console.log({nStates,last,strictExceptions:wrong.map(x=>x[0]),shifts});