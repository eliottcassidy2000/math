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


const {C,all,rev}=census(6);
for(const t of [42,60,195])check(C[t]===42&&C[t^all]===92&&rev(t)!==t,"actual black line");
for(const r of [2,4,8,16,32]){
 const m=r*r-r+1, rem=x=>((x%m)+m)%m, W=(a,b)=>Math.max(Math.abs(a),Math.abs(b),Math.abs(a+b));
 let first=Infinity;
 for(let a=-r;a<=r;a++)for(let b=-r;b<=r;b++)if((a||b)&&rem(a+r*b)===0)first=Math.min(first,W(a,b));
 check(first===r,"first deck return");
 const S=[0,1,r],nbr=(s,x)=>S.map(c=>rem(x+(s?-c:c)));
 for(let x=0;x<m;x++)for(const y of nbr(0,x))check(nbr(0,rem(r*y-r)).includes(rem(r*x)),"sixfold rotation");
 // Explicit nonbacktracking wrap colors, even positions use L->R and odd use R->L.
 const w=Array.from({length:r},(_,i)=>[1,i===r-1?r:0]).flat();
 let x=0;const seen=new Set();
 for(let z=0;z<w.length;z++){
   const node=(z%2)+":"+x;check(!seen.has(node),"simple new cycle");seen.add(node);
   check(w[z]!==w[(z+1)%w.length],"no reversal");
   x=rem(x+(z%2?-1:1)*w[z]);
 }
 check(x===0,"wrap closes");
 console.log(JSON.stringify({r,m,vertices:2*m,first:2*first}));
}
