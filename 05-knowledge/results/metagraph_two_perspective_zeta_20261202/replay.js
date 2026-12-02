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

function read(n,keep,k){
 const {C,rev,all}=census(n), darts=[];
 for(let x=0;x<C.length;x++)if(keep(C[x],C[x^all],C,rev))darts.push(x);
 const fibers=new Map();
 for(const x of darts){const v=C[x];if(!fibers.has(v))fibers.set(v,[]);fibers.get(v).push(x);}
 const nbr=new Map(darts.map(x=>[x,fibers.get(C[x]).filter(y=>x!==y).map(y=>y^all)]));
 let m=0,t=0;
 for(const x of darts){
  let a=new Map([[x,1]]);
  for(let i=0;i<k;i++){const b=new Map();for(const [v,h] of a)for(const w of nbr.get(v))b.set(w,(b.get(w)||0)+h);a=b;}
  m+=a.get(x)||0;t+=a.get(rev(x))||0;
 }
 return [darts.length,m,t,(m-t)/2];
}
for(let j=1;j<=7;j++)check(read(4,()=>true,j).join()==="8,2,2,0","one-loop zeta on four vertices");
const keep=(a,b,C,rev)=>{
 const a0=Math.min(a,C[rev(a)]),b0=Math.min(b,C[rev(b)]);
 return Math.min(a0,b0)===921&&Math.max(a0,b0)===1340;
};
const r=read(7,keep,2);
check(r.join()==="32,96,128,-16","balanced 4+4 local nonbacktracking trace");
console.log("Verified order four, and the actual order-seven 4+4 bundle's straight and twisted traces.");
