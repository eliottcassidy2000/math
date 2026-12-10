"use strict";
// Exact color equality is checked by sorting scores and enumerating within the equal-score blocks.
// Default: shell census 5..16. Pass the upper limit (<=30), or --full8 for the entire 8-board.

function census(n){
 const pairs=[], adj0=[]; for(let i=0;i<n;i++){adj0.push(i+1<n?(1<<(i+1)):0); for(let j=i+2;j<n;j++)pairs.push([i,j]);}const d=pairs.length,S=1<<d,full=(1<<n)-1;
 const ix=pairs.map(([i,j])=>pairs.findIndex(([a,b])=>a===n-1-j&&b===n-1-i));
 const refl=new Uint32Array(S); for(let x=1;x<S;x++){let u=x&-x;refl[x]=refl[x^u]|(1<<ix[31-Math.clz32(u)]);}
 const init0=new Uint16Array(S),adj=new Int32Array(n), pos=new Int8Array(n), forward=S-1;let color=0,pathCt=0;
 function visit(depth,mask,u){
   pos[depth]=u;
   if(depth===n-1){let y=0;for(let k=0;k<d;k++)if(adj[pos[pairs[k][0]]]&(1<<pos[pairs[k][1]]))y|=1<<k;
      if(init0[y]&&init0[y]!==color)throw Error("overlap");
      init0[y]=init0[refl[y]]=color;pathCt++;return;}
   let c=adj[u]&mask;
   while(c){const j=c&-c;visit(depth+1,mask^j,31-Math.clz32(j));c^=j;}
 }
 for(let x=0;x<S;x++)if(!init0[x]){
   color++; adj.set(adj0);for(let k=0;k<d;k++){const [i,j]=pairs[k];if(x&(1<<k))adj[i]|=1<<j;else adj[j]|=1<<i;}
   for(let i=0;i<n;i++)visit(0,full^(1<<i),i);
   if(init0[x]!==color)throw Error("missing normalized self");
 }
 function refine(old,oldCount,isFirst){
   const next=new Uint32Array(S);const counts=new Uint32Array(oldCount+1);let rct=0;
   for(let x=0;x<S;x++)if(x<=refl[x]){counts[old[x]]++;rct++;}
   let work=0;for(let i=1;i<=oldCount;i++)if(counts[i]>1)work+=counts[i];
   const block=d+1, stored=(isFirst?new Uint16Array(block*work):new Uint32Array(block*work));
   const ids=new Uint32Array(work),tablePow=2**Math.ceil(Math.log2(Math.max(2,work*2))),tab=new Uint32Array(tablePow),mask=tablePow-1;
   const tmp=isFirst?new Uint16Array(d):new Uint32Array(d); const single=new Uint32Array(oldCount+1);
   let num=0,rows=0,collision=0;
   for(let x=0;x<S;x++)if(x<=refl[x]){
     const c=old[x];let out=0;
     if(counts[c]===1){if(!single[c])single[c]=++num;out=single[c];}
     else {
       for(let k=0;k<d;k++)tmp[k]=old[x^(1<<k)];tmp.sort();
       let h=Math.imul(c+1,0x9e3779b1);for(let k=0;k<d;k++)h=Math.imul(h^tmp[k],0x5bd1e995);
       let t=(h^(h>>>16))&mask;find: for(;;){let s=tab[t]-1;if(s<0){
           const j=rows++;tab[t]=j+1;const at=j*block;stored[at]=c;stored.set(tmp,at+1);ids[j]=++num;out=num;break;
         }
         let at=s*block;if(stored[at]===c){for(let k=0;k<d;k++)if(stored[at+1+k]!==tmp[k]){collision++;t=(t+1)&mask;continue find;}out=ids[s];break;}
         collision++;t=(t+1)&mask;
       }
     }
     next[x]=next[refl[x]]=out;
   }
   return {next,num,work,rct,hashProbes:collision};
 }
 const res=[color];const t=[{paths:pathCt}];let old=init0,num=color;let fin;
 for(let k=0;k<6;k++){let x=refine(old,num,k===0);res.push(x.num);t.push({work:x.work,hashProbes:x.hashProbes});
    old=x.next;fin=x;if(x.num===x.rct||x.num===num)break;num=x.num;
 }
 const shell=[];for(let k=0;k<d;k++)for(let l=k+1;l<d;l++){let x=forward^(1<<k)^(1<<l);if(x<=refl[x])shell.push({x,initial:init0[x],final:old[x]});}
 if(fin.num===fin.rct){for(let x=0;x<S;x++){if(old[x]!==old[refl[x]])throw Error("symmetry");}}
 return {n,d,S,orbitCount:fin.rct,stages:res,metrics:t,secondShell:shell.length,secondShellInitial:new Set(shell.map(a=>a.initial)).size,secondShellFinal:new Set(shell.map(a=>a.final)).size};
}

function shellCensus(n){
 const pairs=[],base=[], rowall=(1<<n)-1;for(let i=0;i<n;i++){base[i]=rowall^((1<<(i+1))-1);for(let j=i+2;j<n;j++)pairs.push([i,j]);}
 const d=pairs.length,q=d+1;const reflect=pairs.map(([i,j])=>pairs.findIndex(([u,v])=>u===n-1-j&&v===n-1-i));
 const reflOf=x=>x.map(t=>reflect[t]).sort((a,b)=>a-b);
 function code(x){let k=1;for(const a of x)k=k*q+a+1;return k;}
 function flip(x,j){const u=x.indexOf(j);if(u>=0)return x.slice(0,u).concat(x.slice(u+1));const a=x.slice();let k=0;while(k<a.length&&a[k]<j)k++;a.splice(k,0,j);return a;}
 const at0=new Map(),at1=new Map(),at2=new Map();
 function enc(outs){
   const po=new Uint8Array(n);
   for(let i=0;i<n;i++){let u=outs[i],s=0;while(u){u&=u-1;s++;}po[i]=s;}
   const seq=Array.from({length:n},(_,i)=>i).sort((i,j)=>po[j]-po[i]),row=new Uint32Array(n);const bounds=[];
   let best=null;
   for(let i=0;i<n;){let j=i+1;while(j<n&&po[seq[i]]===po[seq[j]])j++;if(j-i>1)bounds.push([i,j]);i=j;}
   function branch(t){
     if(t===bounds.length){for(let k=0;k<n;k++){let m=0,y=outs[seq[k]];for(let j=0;j<n;j++)m|=((y>>>seq[j])&1)<<j;row[k]=m;}const s=String.fromCharCode(...Array.from(row).flatMap(v=>[v&65535,v>>>16]));if(best===null||s<best)best=s;return;}
     const [a,b]=bounds[t];perm(a);function perm(i){if(i===b){branch(t+1);return;}for(let j=i;j<b;j++){const v=seq[i];seq[i]=seq[j];seq[j]=v;perm(i+1);seq[j]=seq[i];seq[i]=v;}}
   }
   branch(0);return best;
 }
 function init(x){
   const k=code(x);let s=at0.get(k);if(s!==undefined)return s;
   const outs=base.slice();for(let j of x){let [u,v]=pairs[j];outs[u]^=1<<v;outs[v]^=1<<u;}
   const rev=outs.map((u,i)=>u^rowall^(1<<i));const a=enc(outs),b=enc(rev);s=a<b?a:b;
   at0.set(k,s);at0.set(code(reflOf(x)),s);return s;
 }
 const sign0=new Map(),sign1=new Map(),sign2=new Map();
 function id(map,s){let a=map.get(s);if(a===undefined){a=map.size;map.set(s,a);}return a;}
 function c0(x){return id(sign0,init(x));}
 function c1(x){return pass(x,at1,sign1,c0);}
 function c2(x){return pass(x,at2,sign2,c1);}
 function pass(x,cache,sign,f){
   const k=code(x);let v=cache.get(k);if(v!==undefined)return v;
   const a=[];for(let j=0;j<d;j++)a.push(f(flip(x,j)));a.sort((a,b)=>a-b);
   v=id(sign,[f(x),...new Set(a)].join(","));cache.set(k,v);cache.set(code(reflOf(x)),v);return v;
 }
 let space=[];
 for(let i=0;i<d;i++)for(let j=i+1;j<d;j++){let x=[i,j];if(code(x)<=code(reflOf(x)))space.push(x);}
 function stage(f){let groups=new Map();for(let x of space){const c=f(x);if(!groups.has(c))groups.set(c,[]);groups.get(c).push(x);}return groups;}
 const a0=stage(c0),a1=new Map();let ka=0;for(const g of a0.values()){const tmp=new Map();for(const x of g){const c=g.length===1?0:c1(x);if(!tmp.has(c))tmp.set(c,[]);tmp.get(c).push(x);}for(const gg of tmp.values())a1.set(ka++,gg);}const collision=Array.from(a1.values()).filter(c=>c.length>1);
 let a2=new Map();for(const G of collision){let N=new Map();for(let x of G){const c=c2(x);if(!N.has(c))N.set(c,[]);N.get(c).push(x);}for(const C of N.values())if(C.length>1)a2.set(code(C[0]),C);}
 return {n,d,shell:space.length,initial:a0.size,first:a1.size,firstBlurs:collision.map(c=>c.map(x=>x.map(z=>pairs[z].map(v=>v+1)))),unresolved:a2.size,unresolvedClasses:[...a2.values()], memo0:at0.size,memo1:at1.size };
}

function shellPathCensus(n){
 const pairs=[],base=[], rowall=(1<<n)-1;for(let i=0;i<n;i++){base[i]=rowall^((1<<(i+1))-1);for(let j=i+1;j<n;j++)pairs.push([i,j]);}
 const d=pairs.length,q=d+1, free=[],adjacent=[];pairs.forEach(([i,j], k)=>(j===i+1?adjacent:free).push(k));const reflect=pairs.map(([i,j])=>pairs.findIndex(([u,v])=>u===n-1-j&&v===n-1-i));
 const reflOf=x=>x.map(t=>reflect[t]).sort((a,b)=>a-b);
 function code(x){let k=1;for(const a of x)k=k*q+a+1;return k;}
 function flip(x,j){const u=x.indexOf(j);if(u>=0)return x.slice(0,u).concat(x.slice(u+1));const a=x.slice();let k=0;while(k<a.length&&a[k]<j)k++;a.splice(k,0,j);return a;}
 const at0=new Map(),at1=new Map(),at2=new Map();
 function enc(outs){
   const po=new Uint8Array(n);
   for(let i=0;i<n;i++){let u=outs[i],s=0;while(u){u&=u-1;s++;}po[i]=s;}
   const seq=Array.from({length:n},(_,i)=>i).sort((i,j)=>po[j]-po[i]),row=new Uint32Array(n);const bounds=[];
   let best=null;
   for(let i=0;i<n;){let j=i+1;while(j<n&&po[seq[i]]===po[seq[j]])j++;if(j-i>1)bounds.push([i,j]);i=j;}
   function branch(t){
     if(t===bounds.length){for(let k=0;k<n;k++){let m=0,y=outs[seq[k]];for(let j=0;j<n;j++)m|=((y>>>seq[j])&1)<<j;row[k]=m;}const s=String.fromCharCode(...Array.from(row).flatMap(v=>[v&65535,v>>>16]));if(best===null||s<best)best=s;return;}
     const [a,b]=bounds[t];perm(a);function perm(i){if(i===b){branch(t+1);return;}for(let j=i;j<b;j++){const v=seq[i];seq[i]=seq[j];seq[j]=v;perm(i+1);seq[j]=seq[i];seq[i]=v;}}
   }
   branch(0);return best;
 }
 function init(x){
   const k=code(x);let s=at0.get(k);if(s!==undefined)return s;
   const outs=base.slice();for(let j of x){let [u,v]=pairs[j];outs[u]^=1<<v;outs[v]^=1<<u;}
   const rev=outs.map((u,i)=>u^rowall^(1<<i));const a=enc(outs),b=enc(rev);s=a<b?a:b;
   at0.set(k,s);at0.set(code(reflOf(x)),s);return s;
 }
 const sign0=new Map(),sign1=new Map(),sign2=new Map();
 function id(map,s){let a=map.get(s);if(a===undefined){a=map.size;map.set(s,a);}return a;}
 function c0(x){return id(sign0,init(x));}
 function c1(x){return pass(x,at1,sign1,c0);}
 function c2(x){return c1(x);} // Only the first omitted-edge signature is used as a certificate.
 function pass(x,cache,sign,f){
   const k=code(x);let v=cache.get(k);if(v!==undefined)return v;
   const a=[];for(const j of adjacent)a.push(f(flip(x,j)));a.sort((a,b)=>a-b);
   v=id(sign,[f(x),...a].join(","));cache.set(k,v);cache.set(code(reflOf(x)),v);return v;
 }
 let space=[];
 let long=0;for(const i of free)for(const j of free)if(i<j){let x=[i,j];if(code(x)<=code(reflOf(x))){if([i,j].some(z=>pairs[z][1]-pairs[z][0]<=4))space.push(x);else long++;}}
 function stage(f){let groups=new Map();for(let x of space){const c=f(x);if(!groups.has(c))groups.set(c,[]);groups.get(c).push(x);}return groups;}
 const a0=stage(c0),a1=new Map();let ka=0;for(const g of a0.values()){const tmp=new Map();for(const x of g){const c=g.length===1?0:c1(x);if(!tmp.has(c))tmp.set(c,[]);tmp.get(c).push(x);}for(const gg of tmp.values())a1.set(ka++,gg);}const collision=Array.from(a1.values()).filter(c=>c.length>1);
 let a2=new Map();for(const G of collision){let N=new Map();for(let x of G){const c=c2(x);if(!N.has(c))N.set(c,[]);N.get(c).push(x);}for(const C of N.values())if(C.length>1)a2.set(code(C[0]),C);}
 return {n,d:free.length,shell:space.length+long,initial:a0.size+long,first:a1.size+long,firstBlurs:collision.map(c=>c.map(x=>x.map(z=>pairs[z].map(v=>v+1)))),unresolved:a2.size,unresolvedClasses:[...a2.values()], memo0:at0.size,memo1:at1.size };
}
if (process.argv.includes("--full8")) console.log(JSON.stringify(census(8), null, 2));
else {const mark=process.argv.indexOf("--path"),pathMode=mark>=0;const max=Number(process.argv[pathMode?mark+1:2] || 16);if(!Number.isInteger(max)||max<5||max>30)throw Error("choose an integer between 5 and 30");for(let n=5;n<=max;n++)console.log(JSON.stringify((pathMode?shellPathCensus:shellCensus)(n)));}
