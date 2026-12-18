// Exact integer replay for the nine-clock cut-matrix equivalence.
// Node: node project-zeros-paley-even-cut-lattice-replay.js
function smith(A){
  A=A.map(r=>r.map(BigInt));const n=A.length,m=A[0].length,d=[];
  for(let k=0;k<Math.min(n,m);k++){
    let is=-1,js=-1;
    for(let i=k;i<n&&is<0;i++)for(let j=k;j<m;j++)if(A[i][j]){is=i;js=j;break;}
    if(is<0)break;
    [A[k],A[is]]=[A[is],A[k]];for(const r of A)[r[k],r[js]]=[r[js],r[k]];
    for(;;){
      let moved=false;
      for(let i=k+1;i<n;i++)if(A[i][k]){
        const q=A[i][k]/A[k][k];
        for(let j=k;j<m;j++)A[i][j]-=q*A[k][j];
        if(A[i][k]){[A[i],A[k]]=[A[k],A[i]];moved=true;break;}
      }
      if(moved)continue;
      for(let j=k+1;j<m;j++)if(A[k][j]){
        const q=A[k][j]/A[k][k];
        for(let i=k;i<n;i++)A[i][j]-=q*A[i][k];
        if(A[k][j]){for(const r of A)[r[j],r[k]]=[r[k],r[j]];moved=true;break;}
      }
      if(moved)continue;
      let non=-1;
      for(let i=k+1;i<n&&non<0;i++)for(let j=k+1;j<m;j++)if(A[i][j]%A[k][k]){non=i;break;}
      if(non<0)break;
      for(let j=k;j<m;j++)A[k][j]+=A[non][j];
    }
    d.push(String(A[k][k]<0n?-A[k][k]:A[k][k]));
  }
 return d;
}
const X=[570,589,185,346,182,372,744,481,976,395,812,595,661,803,103,206,902,285];
const wt=x=>x?1+wt(x&(x-1)):0;
const E=X.slice(0,10).flatMap((_,i)=>Array.from({length:i},(_,j)=>(1<<i)|(1<<j)));
const raw=[...new Set(X.flatMap((x,i)=>X.slice(0,i).map(y=>x^y)))];
for(const [omit,expected] of [[0,{1:8,2:28,4:8,8:1}],[1,{1:8,2:28}]]){
 const edges=E.filter(e=>!(e&omit));
 const A=[...new Set(raw.map(z=>z&~omit))].map(z=>edges.map(e=>+(wt(z&e)===1)));
 const count=smith(A).reduce((s,x)=>(s[x]=(s[x]||0)+1,s),{});
 if(JSON.stringify(count)!==JSON.stringify(expected))throw Error(JSON.stringify(count));
 console.log({omit,rows:A.length,count});
}