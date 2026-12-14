'use strict';
const assert=require('node:assert/strict');
let folds=0, matrices=0;
function k(n,s){let z=0;for(let i=0;i<=s;i++)if((i&(n+s))===i)z++;return z;}
for(let s=1;s<=8;s*=2)for(let n=0;n<2*s;n++){
  let actual=0;
  for(let u=0;u<(1<<(s+1));u++){
    let v=[...Array(n).fill(0),...Array.from({length:s+1},(_,j)=>2*((u>>j)&1))];
    while(v.length>1)v=v.slice(1).map((x,j)=>Math.abs(x-v[j]));
    let parity=0;
    for(let i=0;i<=s;i++)if(((s-i)&(n+s))===s-i)parity^=(u>>i)&1;
    assert.equal(v[0],2*parity); actual+=v[0]===2;folds++;
  }
  assert.equal(actual,1<<s);
}
const mod=(x,p)=>(x%p+p)%p;
function pow(x,e,p){let y=1;while(e){if(e%2)y=y*x%p;x=x*x%p;e=Math.floor(e/2);}return y;}
function fullRank(A,p){
  for(let j=0;j<A.length;j++){
    let h=j;while(h<A.length&&!A[h][j])h++;
    if(h===A.length)return false;
    [A[j],A[h]]=[A[h],A[j]];
    const inv=pow(A[j][j],p-2,p);
    for(let i=j+1;i<A.length;i++){
      const m=A[i][j]*inv%p;
      if(m)for(let v=j;v<A.length;v++)A[i][v]=mod(A[i][v]-m*A[j][v],p);
    }
  }
  return true;
}
for(let s=1;s<=32;s*=2)for(const [a,b,p] of [[1,2,2],[-1,3,3],[4,5,5],[5,7,7],[3,8,2]]){
 const P=2*s, K=Array.from({length:P},(_,i)=>k(i,s));
 assert.deepEqual(K.flatMap((v,i)=>v===s+1?[i]:[]),[s-1]);
 const w=K.map(v=>mod(pow(b,s+1,p)-pow(a,v,p)*pow(b,s+1-v,p),p));
 assert.equal(w.filter(Boolean).length,1);
 assert.ok(fullRank(w.map((_,i)=>w.map((_,j)=>w[(i+j)%P])),p));matrices++;
}
console.log({folds,matrices});
