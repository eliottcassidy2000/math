import assert from 'node:assert/strict';
const gcd=(a,b)=>b?gcd(b,a%b):a;
let total=0,frames=0;
for(let q=2;q<=46;q++){
 const G=Array.from({length:q-1},(_,i)=>i+1).filter(x=>gcd(q,x)===1),m=G.length,n=4*m+1;
 function T(a){
  const X=Array.from({length:n},()=>Array(n).fill(0));
  const e=(i,j,t)=>{X[i][j]=t;X[j][i]=-t;};
  for(let i=0;i<2*m;i++){e(2*i,2*i+1,-1);e(2*i,n-1,1);e(n-1,2*i+1,1);
   for(let j=i+1;j<2*m;j++){
    const b=i<m&&j>=m&&a!==null&&G[j-m]===a*G[i]%q?1:-1;
    for(let x=0;x<2;x++)for(let y=0;y<2;y++)e(2*i+x,2*j+y,b*(x===y?1:-1));
   }
  }
  for(let i=0;i<n;i++){assert.equal(X[i].reduce((x,y)=>x+y,0),0);for(let j=0;j<n;j++)assert.equal(Math.abs(X[i][j]),i===j?0:1);}
  return X;
 }
 const base=T(null);for(const a of G){const A=T(a);frames++;
  for(let i=0;i<m;i++)for(let j=0;j<m;j++){
   let z=0;for(let x=0;x<2;x++)for(let y=0;y<2;y++)z+=(x===y?1:-1)*(A[2*i+x][2*(m+j)+y]-base[2*i+x][2*(m+j)+y]);
   assert.equal(z,G[j]===a*G[i]%q?8:0);total++;
  }
 }
}
console.log({frames,total});
