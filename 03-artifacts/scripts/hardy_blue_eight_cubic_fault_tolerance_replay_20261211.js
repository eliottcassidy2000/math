function canonical(n,E){
  const A=Array.from({length:n},()=>Array(n).fill(0));
  for(const [u,v] of E){A[u][v]++;if(u!==v)A[v][u]++}
  let best=null;
  for(let root=0;root<n;root++){
    const p=[root], on=Array(n).fill(false);on[root]=true;
    const dfs=(i)=>{
      if(i===n){
        let key='';
        for(let j=0;j<n;j++)for(let k=0;k<=j;k++)key+=A[p[j]][p[k]];
        if(best===null || key<best)best=key;return;
      }
      const U=A[p[i]].flatMap((z,q)=>z&&!on[q]?[q]:[]);
      for (const q of U)on[q]=true;
      function order(j){
        if(j===U.length){p.push(...U);dfs(i+1);p.length-=U.length;return}
        for(let k=j;k<U.length;k++){
          [U[j],U[k]]=[U[k],U[j]];
          order(j+1);
          [U[j],U[k]]=[U[k],U[j]];
        }
      }
      order(0);for(const q of U)on[q]=false;
    };dfs(0);
  }
  return best;
}
const n=8,deg=Array(n).fill(3),list=[],seen=new Map();let labeled=0;
function rec(){
 const i=deg.findIndex(x=>x>0);
 if(i<0){
  let mask=1,last=0;while(last!==mask){last=mask;for(const [u,v] of list)if(mask&(1<<u|1<<v))mask|=1<<u|1<<v;}
  if(mask!==255)return;
  labeled++;const key=canonical(n,list);if(!seen.has(key))seen.set(key,list.map(e=>e.slice()));return;
 }
 const d=deg[i];deg[i]=0;
 function pick(j,k){if(!k){rec();return;}for(let t=j;t<n;t++)if(deg[t]){deg[t]--;list.push([i,t]);pick(t+1,k-1);list.pop();deg[t]++;}}
 pick(i+1,d);deg[i]=d;
}
rec();
function probe(E){
 const baseVerts=8,W=[],deg=Array(baseVerts);
 for(let z=1;z<1<<12;z++){
  deg.fill(0);let V=0;
  E.forEach(([u,v],i)=>{if(z>>i&1){V|=1<<u|1<<v;deg[u]^=1;deg[v]^=1}});
  if(deg.some(Boolean))continue;
  let C=V&-V,Last=0;while(Last!==C){Last=C;E.forEach(([u,v],i)=>{if((z>>i&1)&&(C&(1<<u|1<<v)))C|=1<<u|1<<v;});}
  let chord=0;E.forEach(([u,v],i)=>{if(!(z>>i&1)&&(V>>u&1)&&(V>>v&1))chord|=1<<i;});
  W.push({z,chord,C:C===V});
 }
 const par=x=>{let b=0;while(x){b^=1;x&=x-1;}return b;};
 const phi=[...new Set(Array.from({length:1<<12},(_,x)=>W.reduce((s,w,j)=>s+(par(w.z&x)<<j),0)))].filter(Boolean);
 const pc=x=>{let b=0;while(x){b++;x&=x-1;}return b;};
 const opt=Array(17).fill(null);
 for(let I=0;I<1<<12;I++){
  const R=W.reduce((s,w,j)=>w.C&&(w.chord&I)===w.chord?s|(1<<j):s,0);
  let d=16;for(const h of phi)d=Math.min(d,pc(R&h));
  const cost=24+4*pc(I);
  for(let j=1;j<=d;j++)if(!opt[j]||cost<opt[j].cost||cost===opt[j].cost&&pc(R)<opt[j].cnt)
   opt[j]={cost,cnt:pc(R),I,words:W.filter((_,j)=>R>>j&1).map(x=>x.z)};
 }
 return {E,out:opt};
}
const o=[...seen.values()].map(probe);
const min5=Math.min(...o.flatMap(x=>x.out[5]?[x.out[5].cost]:[]));
let nine=0, fewest=Infinity;
for(const {E,out} of o){
 const a=out[3];if(!a||a.cost!==24)continue;
 const w=a.words;
 const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
 const rows=[...new Set(Array.from({length:4096},(_,z)=>w.reduce((b,v,j)=>b|((pc(z&v)%2)<<j),0)))];
 for(let mask=1;mask<1<<w.length;mask++)if(pc(mask)===9){
  const C=new Set(rows.map(row=>row&mask)),H=Array(10).fill(0);
  for(const c of C)H[pc(c)]++;
  if(C.size===32&&!H[1]&&!H[2]){nine++;fewest=Math.min(fewest,H[3]);}
 }
}
if(labeled!==19320||seen.size!==5||min5!==32||nine!==29||fewest!==6)
 throw Error(JSON.stringify({labeled,shapes:seen.size,min5,nine,fewest}));
console.log({labeled,shapes:seen.size,min5,nine,fewest,table:o.map(k=>k.out.map(r=>r?.cost))});
