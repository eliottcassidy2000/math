// Exact rooted observers for the fixed-path tournament cube. Run with Node.
function maps(n){
const chords=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)chords.push([i,j]);
const K=1<<chords.length,c=new Int32Array(K);c.fill(-1);let count=0;
for(let x=0;x<K;x++)if(c[x]<0){let adj=new Int32Array(n);for(let j=0;j<n-1;j++)adj[j]|=1<<(j+1);
for(let k=0;k<chords.length;k++){const [i,j]=chords[k];if(x>>k&1)adj[i]|=1<<j;else adj[j]|=1<<i;}
function walk(P,used){const h=P.length;if(h===n){let a=0,b=0;for(let k=0;k<chords.length;k++){let [i,j]=chords[k];a|=(adj[P[i]]>>P[j]&1)<<k;b|=(adj[P[n-1-j]]>>P[n-1-i]&1)<<k;}c[a]=c[b]=count;return;}
let opt=(h?adj[P[h-1]]:(1<<n)-1)&~used;while(opt){const bit=opt&-opt;opt^=bit;P.push(31-Math.clz32(bit));walk(P,used|bit);P.pop();}}
walk([],0);count++;}
const refl=chords.map(([i,j])=>chords.findIndex(([k,l])=>k===n-1-j&&l===n-1-i));
function R(x){let z=0;for(let i=0;i<refl.length;i++)z|=(x>>i&1)<<refl[i];return z;}
const reps=Array.from({length:K},(_,x)=>x).filter(x=>x<=R(x));
const unary=Array.from({length:K},(_,x)=>{const m=new Map;for(let i=0;i<chords.length;i++){const l=c[x^(1<<i)];m.set(l,(m.get(l)??0)+1);}
return [...m].sort((a,b)=>a[0]-b[0]);});
const sump=(fn)=>{const m=new Map;for(const x of reps){const a=fn(x);let s=m.get(a);if(!s){s=[];m.set(a,s);}s.push(x);}return m;};return {chords,K,c,count,reps,refl,R,unary,sump};
}

function optimize(n){
 const {K,c,refl,R,unary,sump}=maps(n);const M=K-1;
 const fix=refl.map((g,i)=>g===i?i:-1).filter(i=>i>=0);
 const first=x=>[c[x],...unary[x].flat()].join(",");
 const groups=n===5?sump(x=>c[x]):sump(first);
 let full=0,depth=0,zero=0; const counts={};
 for(const v of groups.values()){
 const w=v.map(x=>x===R(x)?1:2), par=Array.from(new Set(v.map(x=>c[x^M])));
 const parMask=par.map(b=>v.reduce((s,x,i)=>s|((c[x^M]===b?1:0)<<i),0));
 const Q=fix.map(b=>v.reduce((s,x,i)=>s|((x>>b&1)<<i),0));
 for(let k=1;k<(1<<par.length)-1;k++)Q.push(parMask.reduce((s,v,i)=>s|((k>>i&1)?v:0),0));
 const memo=new Map;
 function cost(S,d){
 if(!(S&(S-1)))return 0;
 if(d===0)return Infinity;const k=S+":"+d;if(memo.has(k))return memo.get(k);
 let mass=w.reduce((s,a,i)=>s+((S>>i&1)?a:0),0), c=Infinity;
 for(const O of Q){const A=O&S,B=A^S;if(A&&B)c=Math.min(c,mass+cost(A,d-1)+cost(B,d-1));}
 memo.set(k,c);return c;
 }
 const d=Math.ceil(Math.log2(v.length));const p=cost((1<<v.length)-1,d);if(!Number.isFinite(p))throw Error("depth target missed");
 counts[d]=(counts[d]??0)+1;depth=Math.max(depth,d);full+=p;
 if(d===0)zero+=w[0];
 }
 return {n,full,counts,depth,zero,K};
}
const optimized=[5,6,7].map(optimize);

function checks(n){
 const {K,c,count,reps,chords,refl,unary,sump}=maps(n), M=K-1, m=chords.length;
 const fixed=refl.map((j,i)=>j===i?i:-1).filter(i=>i>=0);
 const first=x=>[c[x],...unary[x].flat()].join(",");
 const pair=x=>c[x]+":"+c[x^M];
 const joint=sump(x=>first(x)+":"+c[x^M]);
 const bad=[...joint.values()].filter(s=>s.length>1);
 const fixedKey=x=>fixed.map(i=>x>>i&1).join("");
 const all=sump(x=>first(x)+":"+c[x^M]+":"+fixedKey(x));
 if(all.size!==reps.length)throw Error("Failed hybrid separation");
 const two=x=>{
  const h=new Map;
  for(let i=0;i<m;i++){const y=x^(1<<i);
    for(const [j,v] of unary[y]){
       const k=count*c[y]+j;h.set(k,(h.get(k)??0)+v);
    }
  }
  return first(x)+":"+[...h].sort((a,b)=>a[0]-b[0]).flat().join(",");
 };
 if(sump(two).size!==reps.length)throw Error("Failed two-step trace separation");
 if(n===5){
   const twoUnresolved=[...sump(pair).values()].filter(v=>v.length>1);
   if(JSON.stringify(twoUnresolved)!=="[[6,43],[14,35]]")throw Error("Wrong loop cases");
   if(twoUnresolved.some(([x,y])=>!((x^y)&4)))throw Error("Wrong fixed chord");
 }
 return {n,count,first:sump(first).size,active:[...sump(first).values()].filter(v=>v.length>1).length,
   paired:sump(pair).size,joint:joint.size,bad:bad.length,fixed,reps:reps.length};
}
const checked=[5,6,7].map(checks);
if(optimized.map(o=>o.full).join()!=="151,123,1942")throw Error("Unexpected optimal bit costs");
console.log({optimized,checked});
