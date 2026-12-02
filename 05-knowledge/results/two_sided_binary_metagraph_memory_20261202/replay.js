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
function calc(n){
 const {C,size,rev,all}=census(n), neighbors=new Map(), colored=new Set();
 for(let x=0;x<C.length;x++){
   const a=C[x],b=C[x^all];if(!neighbors.has(a))neighbors.set(a,new Set());
   neighbors.get(a).add(b);colored.add(a+":"+b+":"+(rev(x)===x));
 }
 let c=0,b=0;const parity=new Map();
 for(const v of neighbors.keys())if(!parity.has(v)){
  c++;let good=true;const stack=[v];parity.set(v,0);
  while(stack.length){const x=stack.pop(),a=parity.get(x);
   for(const y of neighbors.get(x)){if(!parity.has(y)){parity.set(y,a^1);stack.push(y);}else if(parity.get(y)===a)good=false;}
  }
  b+=+good;
 }
 const k=neighbors.size,q=[...neighbors.values()].reduce((s,t)=>s+t.size,0);
 return {n,k,c,b,q,colors:colored.size,linear:2*k-c-b,trans:[...neighbors.get(0)].map(y=>[y,size[y]])};
}

const expected=[[3,2,1,1,2,2],[4,4,1,0,7,7],[5,12,1,0,50,23],[6,56,1,0,732,111],[7,456,1,0,24654,911],[8,6880,1,0,1821889,13759]];
for(const [n,k,c,b,q,linear] of expected){
 const a=calc(n);check(a.k===k&&a.c===c&&a.b===b&&a.q===q&&a.linear===linear,"census");console.log(JSON.stringify(a));
}
const mat=(n,f)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)));
const mul=(A,B)=>mat(A.length,(i,j)=>A[i].reduce((s,x,k)=>s+x*B[k][j],0));
function embed(A,B){
 const n=A.length,C=mat(3*n,()=>0);
 for(let i=0;i<3*n;i++)for(let j=i+1;j<3*n;j++){
   const p=Math.floor(i/n),q=Math.floor(j/n), x=i%n,y=j%n;
   C[i][j]=p===q? +(x<y):p===0&&q===1?A[x][y]:p===1&&q===2?B[x][y]:0;
   C[j][i]=1-C[i][j];
 }
 return C;
}
for(let n=1;n<=8;n++)for(let i=0;i<31;i++){
 const A=mat(n,(x,y)=>(i*11+x*7-y*13+x*y)%37);
 const B=mat(n,(x,y)=>(i*13-x*3+y*19+x*y)%43);
 const C=embed(A,B), R=mul(C,C), D=mul(A,B);
 for(let x=0;x<n;x++)for(let y=0;y<n;y++)check(R[x][2*n+y]===D[x][y],"single block multiplication");
}
console.log("Verified the metagraph census and the three-panel product.");
