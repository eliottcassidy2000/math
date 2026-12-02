"use strict";
const check=(p,msg)=>{if(!p)throw Error(msg||"check failed")};
function census(n){
  const pos=Array.from({length:n},()=>Array(n).fill(-1)), pairs=[];
  for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){
    pos[i][j]=pairs.length;pairs.push([i,j]);
  }
  const N=1<<pairs.length, all=N-1, full=(1<<n)-1;
  const mirror=pairs.map(([i,j])=>pos[n-1-j][n-1-i]);
  const rev=x=>{let r=0;while(x){const y=x&-x;x^=y;r|=1<<mirror[31-Math.clz32(y)]}return r};
  const C=new Int32Array(N).fill(-1), size=[], outs=new Int32Array(n), path=new Int32Array(n);
  for(let x=0;x<N;x++)if(C[x]<0){
    outs.fill(0);
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
      if(j>i+1&&(x&(1<<pos[i][j])))outs[j]|=1<<i;else outs[i]|=1<<j;
    }
    let slots=0;
    const dfs=(used,d,v)=>{
      path[d-1]=v;
      if(d===n){
        let y=0;
        for(let k=0;k<pairs.length;k++){const [i,j]=pairs[k];if(outs[path[j]]&(1<<path[i]))y|=1<<k}
        if(C[y]<0){C[y]=x;slots++}else check(C[y]===x,"class overlap");
        return;
      }
      let next=outs[v]&~used&full;
      while(next){const z=next&-next;next^=z;dfs(used|z,d+1,31-Math.clz32(z))}
    };
    for(let i=0;i<n;i++)dfs(1<<i,1,i);
    check(slots%2===1,"odd fibre");size[x]=slots;
  }

  return {C,size,rev,all};
}


function lane(n){
 const {C,size}=census(n),pairs=[];
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)pairs.push([i,j]);
 const make=t=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{
   if(i===j)return 0;if(i>j)return +(i>j+1&&!!(t&(1<<pairs.findIndex(([a,b])=>a===j&&b===i))));
   return j===i+1?1:+!(t&(1<<pairs.findIndex(([a,b])=>a===i&&b===j)));
 }));
 function H(A){
  const P=new Uint32Array((1<<n)*n),N=1<<n;
  for(let i=0;i<n;i++)P[(1<<i)*n+i]=1;
  for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(P[s*n+i])
    for(let j=0;j<n;j++)if(!(s&(1<<j))&&A[i][j])P[(s|1<<j)*n+j]+=P[s*n+i];
  return P.slice((N-1)*n).reduce((s,a)=>s+a,0);
 }
 function norm(A){
   const p=[];
   for(let v=0;v<n;v++){let i=p.findIndex(u=>A[v][u]);if(i<0)i=p.length;p.splice(i,0,v);}
   let m=0;for(let k=0;k<pairs.length;k++){const [i,j]=pairs[k];if(A[p[j]][p[i]])m|=1<<k;}
   return C[m];
 }
 const heights=new Uint16Array(C.length),sets=new Map();
 size.forEach((_,i)=>{const h=H(make(i));heights[i]=h;if(!sets.has(h))sets.set(h,[]);sets.get(h).push(i);});
 let reached=new Map((sets.get(23)||[]).map(x=>[x,[x]])),rows=[];
 let highest=null,firstGap=null;
 for(let h=23;reached.size;h+=2){
   rows.push([h,reached.size,sets.get(h)?.length??0,[...reached.keys()].sort((a,b)=>a-b)]);highest=[...reached.values()][0];firstGap=h+2;
   const next=new Map();
   for(const [i,seq] of reached){const A=make(i);
    for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){
     A[a][b]^=1;A[b][a]^=1;const j=norm(A);
     if(heights[j]===h+2&&!next.has(j))next.set(j,[...seq,j]);
     A[a][b]^=1;A[b][a]^=1;
    }
   }
   reached=next;
 }
 const bridges=[];
for(const i of sets.get(25)||[]){const A=make(i);for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){
 A[a][b]^=1;A[b][a]^=1;const j=norm(A);if(heights[j]===27)bridges.push([i,a,b,j]);A[a][b]^=1;A[b][a]^=1;
}}
return {n,rows,highest,firstGap,realizedFirst:sets.get(firstGap)?.length??0,bridges,classes:Object.fromEntries([23,25,27].map(h=>[h,sets.get(h)]))};
}

const r=lane(7);
check(JSON.stringify(r.rows[1])==="[25,4,5,[45,75,928,1376]]","ancestors at 25");
check(JSON.stringify(r.bridges)==="[[19,0,3,17],[19,0,4,23]]","exits at 25");
check(r.firstGap===27&&r.realizedFirst===7,"composition obstruction");
console.log(JSON.stringify(r));

function search(n){
 const adj=Array.from({length:n+1},(_,i)=>Array.from({length:n},(_,j)=>j+1).filter(j=>i!==j&&Number.isInteger(Math.sqrt(i+j))));
 const full=(1n<<BigInt(n))-1n, bit=adj.map((_,i)=>i?1n<<BigInt(i-1):0n),mk=adj.map(row=>row.reduce((a,j)=>a|bit[j],0n)),p=[], ans=[];
 const dfs=(x,un)=>{
  p.push(x);
  if(!un){if(p[0]<x)ans.push([...p]);p.pop();return;}
  let comp=bit[x],old=0n,w=un|comp;
  while(old!==comp){old=comp;for(let j=1;j<=n;j++)if(comp&bit[j])comp|=mk[j]&w;}
  if(comp===w)for(const y of adj[x])if(un&bit[y])dfs(y,un^bit[y]);
  p.pop();
 };
 for(let i=1;i<=n;i++)dfs(i,full^bit[i]);
 return {n,ans,adj};
}

const steps=[];
const pack=P=>P.slice(1).map((v,i)=>{let u=P[i];if(u>v)[u,v]=[v,u];return 64*u+v;});
const cost=(e,f)=>e.filter(x=>!f.has(x)).length;
let prev=search(25).ans.map(p=>({p,e:pack(p),pure:true,tot:0,best:0,hist:[],ph:[p]}));
steps.push([25,prev.length,prev.length,0,0]);
for(let n=26;n<=32;n++){
 const curr=search(n).ans.map(p=>{
   const E=new Set(pack(p));
   const cand=prev.map(a=>[a,cost(a.e,E)]);
   const best=Math.min(...cand.map(([a,c])=>Math.max(a.best,c)));
   const [a,c]=cand.reduce((old,x)=>x[0].tot+x[1]<old[0].tot+old[1]?x:old);
   return {p,e:[...E],pure:cand.some(([a,c])=>a.pure&&c===0),tot:a.tot+c,best,hist:[...a.hist,c],ph:[...a.ph,p]};
 });
 steps.push([n,curr.length,curr.filter(x=>x.pure).length,Math.min(...curr.map(x=>x.tot)),Math.min(...curr.map(x=>x.best))]);
 prev=curr;
}
const win=prev.reduce((a,b)=>a.tot<=b.tot?a:b);

check(JSON.stringify(steps)==="[[25,10,10,0,0],[26,12,2,0,0],[27,35,0,2,1],[28,52,0,5,3],[29,19,0,10,3],[30,20,0,11,3],[31,349,0,11,3],[32,392,0,11,3]]","exact square-path repair budgets");
let cs=Array(26).fill(0),hist=[];
const {adj}=search(25);
for(let k=0;k<4;k++){
 const mp=new Map();
 cs=cs.map((v,i)=>{
  if(!i)return -1;
  const sig=v+":"+adj[i].map(x=>cs[x]).sort((a,b)=>a-b).join(",");
  if(!mp.has(sig))mp.set(sig,mp.size);return mp.get(sig);
 });
 hist.push(mp.size);
}
check(hist.join()==="4,12,23,25","rigidity");
console.log(JSON.stringify({steps,hist,repairSequence:win.hist}));

