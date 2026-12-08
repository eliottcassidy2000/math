const n=6,V=Array.from({length:n},(_,i)=>i),P=V.flatMap(i=>V.filter(j=>j>i).map(j=>[i,j])),E=P.filter(([i,j])=>j-i>1);
const all=(1<<P.length)-1,N=1<<E.length;
const sig=E.map(([i,j])=>E.findIndex(([a,b])=>a===5-j&&b===5-i));
const perm=[];function pr(a,b){if(!b.length)perm.push(a);else for(const x of b)pr([...a,x],b.filter(y=>y!==x));}pr([],V);
const idx=V.map(i=>V.map(j=>i<j?P.findIndex(([a,b])=>a===i&&b===j):P.findIndex(([a,b])=>a===j&&b===i)));
const fast=perm.map(w=>P.map(([i,j])=>[idx[w[i]][w[j]],w[i]>w[j]?1:0]));
function mask(t){return P.reduce((m,[i,j],k)=>m|((j-i===1?1:(t>>E.findIndex(([a,b])=>a===i&&b===j))&1)<<k),0)}
function scan(b){let c=all,a=0;for(const row of fast){let z=0;for(let i=0;i<row.length;i++){const [bit,sg]=row[i];z|=(((b>>bit)&1)^sg)<<i}a+=z===b;c=Math.min(c,z)}return {c,a}}
const cls=[],aut=new Map(), refl=[];
for(let t=0;t<N;t++){
 const {c,a}=scan(mask(t));cls[t]=c;aut.set(c,a);
 refl[t]=sig.reduce((m,j,i)=>m|(((t>>i)&1)<<j),0)
}
const table=new Map(),mer=new Map(), C=[];
for(let t=0;t<N;t++){let c=cls[t],d=cls[refl[t]];C[c]=d;const id=Math.min(c,d);
 if(!mer.has(id))mer.set(id,{self:c===d,a:aut.get(c),frames:0,blue:0});const v=mer.get(id);v.frames++;if(t===refl[t])v.blue++;
}
const flips=new Map();
for(let t=0;t<N;t++){
 const u=Math.min(cls[t],cls[refl[t]]), s=N-1-t,v=Math.min(cls[s],cls[refl[s]]);
 flips.set(u+","+v,(flips.get(u+","+v)||0)+1);
}
for(const [k,a] of flips){const [u,v]=k.split(",").map(Number);if(flips.get(v+","+u)!==a)throw Error("balance");}
for(const [c,a] of aut)table.set(a,1+(table.get(a)||0));
const mh={};for(const v of mer.values()){
 const k=v.a+"/"+Number(v.self);
 if(!mh[k])mh[k]=[0,0,0,0];
 mh[k][0]++;mh[k][1]+=v.frames;mh[k][2]+=v.blue;mh[k][3]+=v.blue>0;
}
console.log({classes:aut.size,merged:mer.size,table:[...table].sort(),mh});

function check(b,m){if(!b)throw Error(m)}
check(aut.size===56&&mer.size===34,"coarse census");
check([...table.entries()].every(([a,m])=>({1:41,3:12,5:2,9:1})[a]===m),"ordinary stabilizers");
const id=t=>Math.min(cls[t],cls[refl[t]]);
function comp(mode){
 const universe=new Set([...mer.keys()].filter(x=>mode!=="blue"||mer.get(x).blue));
 const t=new Map([...universe].map(i=>[i,new Set()]));
 for(let j=0;j<N;j++){
  const s=N-1-j,isBlue=j===refl[j];
  if(mode==="blue"&&!isBlue||mode==="black"&&isBlue)continue;
  const a=id(j),b=id(s);t.get(a).add(b);t.get(b).add(a)
 }
 const seen=new Set(),sizes=[];
 for(const i of universe)if(!seen.has(i)){
   const s=[i];seen.add(i);
   for(let j=0;j<s.length;j++)for(const z of t.get(s[j]))if(!seen.has(z)){seen.add(z);s.push(z)}
   sizes.push(s.length)
 }
 return sizes.sort((a,b)=>a-b);
}
const comps=["all","blue","black"].map(comp);
check(JSON.stringify(comps)===JSON.stringify([[34],[12],[1,1,32]]),"components");
const cech=[...mer.values()].reduce((s,x)=>s+x.frames**2*x.a*(x.self?2:1),0);
const bare=[...mer.values()].reduce((s,x)=>s+x.frames**2,0);
check(cech===59392&&bare===48724,"Cech cardinalities");
check([...mer.values()].reduce((s,x)=>s+x.blue,0)===64,"blue Tate orbits");
const start=id(N-1),next=id(0),follow=[];
for(const [k,e] of flips){const [a,b]=k.split(",").map(Number);if(a===next)follow.push([b,e]);}
check(mer.get(start).frames===1&&mer.get(next).frames===17&&follow.length===8
 &&follow.some(([b,e])=>b===start&&e===1),"reframing changes transfer");
console.log({comps,cech,bare,fromTransitive:[start,next,follow]});
